from __future__ import annotations

import collections
import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdDistGeom
from rdkit.Geometry import Point3D

from .academic_opls_parameterization import (
    SUPPORTED_ACADEMIC_OPLS_BACKENDS,
    backend_root_name,
)
from .audit import (
    package_audit_path,
    read_json,
    resolve_package_audit_path,
    utc_timestamp,
    write_csv_rows,
    write_json,
)
from .cu_state_forcefield import state_to_gromacs_residue
from .fixed_z_box import DRY2D_XLINK_PLACEMENT_MARGIN_A, enforce_fixed_z_gro
from .selector_runtime import require_selector_runtime
from .v5_balanced_selector import (
    DEFAULT_SELECTOR_DISTANCE_WINDOW_A,
    ReactionSiteDefinition,
    SelectorFailure,
    V5SelectorConfig,
    run_selector as run_v5_selector,
    validate_selector_distance_window,
)
from .bulk3d_selector import Bulk3DSelectorConfig, run_bulk3d_selector
from .bulk3d_pair_rules import bulk3d_pair_contract
from .periodic_geometry import mic_delta
from .topology_uniformity import effective_dry2d_pair_cap


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


SELECTOR_PLAN_PROVENANCE_VERSION = "selector_plan_single_invocation_v1"
DRY2D_SELECTOR_DISTANCE_POLICIES = (
    "window",
    "strict-window",
    "topology_only_experimental",
)
CROSSLINKER_AXIS_ORIENTATION_POLICY_VERSION = (
    "crosslinker_endpoint_axis_wall_orientation_v2"
)


def _dry2d_selector_runtime_settings(
    selector_distance_policy: str,
) -> dict[str, Any]:
    if selector_distance_policy not in DRY2D_SELECTOR_DISTANCE_POLICIES:
        raise ValueError(
            f"Unsupported dry2d selector distance policy: {selector_distance_policy}"
        )
    topology_only = selector_distance_policy == "topology_only_experimental"
    return {
        "candidate_pool": 0 if topology_only else 8000,
        "candidate_graph": (
            "complete_crosschain" if topology_only else "bounded_per_chain_pair"
        ),
        "distance_weight": 0.0 if topology_only else 0.5,
    }
CROSSLINKER_TARGET_FALLBACK_POLICY_VERSION = (
    "crosslinker_full_envelope_target_fallback_v1"
)
CROSSLINKER_DEFERRED_REPAIR_INITIALIZATION_POLICY_VERSION = (
    "dry2d_linker_type_deferred_repair_initialization_v2"
)


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _selector_seed(geometry_mode: str, candidate_index: int) -> int:
    base = 731947 if geometry_mode == "periodic_3d_bulk" else 1009179
    return base + 104729 * int(candidate_index)


def _selector_contract(
    *,
    chains: int,
    cus_per_chain: int,
    crosslinks: int,
    candidate_index: int,
    geometry_mode: str,
    selector_distance_policy: str = "window",
    selector_distance_window_A: tuple[float, float] = DEFAULT_SELECTOR_DISTANCE_WINDOW_A,
    bulk3d_strict_pair_cap: int | None = None,
) -> dict[str, Any]:
    effective_policy = (
        "window" if geometry_mode == "periodic_3d_bulk" else selector_distance_policy
    )
    dry2d_settings = (
        None
        if geometry_mode == "periodic_3d_bulk"
        else _dry2d_selector_runtime_settings(effective_policy)
    )
    contract = {
        "chains": int(chains),
        "cus_per_chain": int(cus_per_chain),
        "crosslinks": int(crosslinks),
        "candidate_index": int(candidate_index),
        "geometry_mode": geometry_mode,
        "pbc_dimensions": "xyz" if geometry_mode == "periodic_3d_bulk" else "xy",
        "seed": _selector_seed(geometry_mode, candidate_index),
        "selector_distance_policy": effective_policy,
        "selector_candidate_pool": (
            None if dry2d_settings is None else dry2d_settings["candidate_pool"]
        ),
        "selector_candidate_graph": (
            None if dry2d_settings is None else dry2d_settings["candidate_graph"]
        ),
        "selector_distance_weight": (
            None if dry2d_settings is None else dry2d_settings["distance_weight"]
        ),
    }
    if geometry_mode == "periodic_3d_bulk" and bulk3d_strict_pair_cap is not None:
        contract["bulk3d_strict_pair_cap"] = bulk3d_strict_pair_cap
    if geometry_mode != "periodic_3d_bulk":
        validate_selector_distance_window(selector_distance_window_A)
        contract["selector_distance_window_A"] = list(selector_distance_window_A)
        contract["effective_pair_cap"] = effective_dry2d_pair_cap(chains, crosslinks)
    return contract


def _current_selector_source(geometry_mode: str) -> Path:
    name = (
        "bulk3d_selector.py"
        if geometry_mode == "periodic_3d_bulk"
        else "v5_balanced_selector.py"
    )
    return Path(__file__).with_name(name).resolve()


def _site_xy(chain_index: int, cu_index: int, chain_count: int) -> tuple[float, float, float]:
    """Deterministic pseudo-coordinate used for selector audits, not atom placement."""
    lane_spacing = 3.0
    cu_spacing = 0.55
    membrane_width = chain_count * lane_spacing
    x = (cu_index * cu_spacing) % membrane_width
    y = chain_index * lane_spacing
    z = 0.15 * ((cu_index + chain_index) % 5)
    return (round(x, 4), round(y, 4), round(z, 4))


def _balanced_endpoints(
    *,
    chain_count: int,
    cus_per_chain: int,
    cu_count_per_cru: int,
    branch_indices: list[int],
    crosslinks: int,
    candidate_index: int = 0,
) -> list[dict[str, Any]]:
    if chain_count < 2:
        raise ValueError("At least two chains are required for inter-chain crosslinking")
    if cus_per_chain <= 0:
        raise ValueError("CUs per chain must be positive")
    endpoint_count = 2 * crosslinks
    if endpoint_count % chain_count:
        raise ValueError("2*crosslinks must be divisible by chain count for hard chain balance")
    endpoints_per_chain = endpoint_count // chain_count
    if not branch_indices:
        raise ValueError("No branch-eligible CU indices were provided")

    if cus_per_chain % cu_count_per_cru:
        raise ValueError(
            f"CUs per chain must be a multiple of CUs per CRU ({cu_count_per_cru})"
        )
    crus_per_chain = cus_per_chain // cu_count_per_cru
    eligible_repeats_by_branch = {
        branch_index: [
            cru_repeat
            for cru_repeat in range(crus_per_chain)
            if cru_repeat * cu_count_per_cru + branch_index
            not in {0, cus_per_chain - 1}
        ]
        for branch_index in branch_indices
    }
    eligible_per_chain = sum(
        len(repeats) for repeats in eligible_repeats_by_branch.values()
    )
    if endpoints_per_chain > eligible_per_chain:
        raise ValueError("Requested crosslinks consume more branch endpoints than available")

    base_branch_quota = endpoint_count // len(branch_indices)
    branch_remainder = endpoint_count % len(branch_indices)
    branch_targets = {
        branch_index: base_branch_quota + (1 if order < branch_remainder else 0)
        for order, branch_index in enumerate(branch_indices)
    }
    branch_counts = {branch_index: 0 for branch_index in branch_indices}
    branch_capacities = {
        branch_index: chain_count * len(eligible_repeats_by_branch[branch_index])
        for branch_index in branch_indices
    }
    over_capacity = {
        branch_index: branch_targets[branch_index] - branch_capacities[branch_index]
        for branch_index in branch_indices
        if branch_targets[branch_index] > branch_capacities[branch_index]
    }
    if over_capacity:
        raise ValueError(
            "Balanced branch-index quotas require terminal CU reaction sites: "
            f"{over_capacity}"
        )
    endpoints: list[dict[str, Any]] = []
    used_by_chain: dict[int, set[tuple[int, int]]] = {
        chain: set() for chain in range(chain_count)
    }
    for chain in range(chain_count):
        for ordinal in range(endpoints_per_chain):
            available = [
                branch_index
                for branch_index in branch_indices
                if branch_counts[branch_index] < branch_targets[branch_index]
                and sum(
                    1
                    for _used_cru, used_branch in used_by_chain[chain]
                    if used_branch == branch_index
                )
                < len(eligible_repeats_by_branch[branch_index])
            ]
            if not available:
                raise ValueError("Could not assign endpoint while preserving branch-index quotas")
            branch_index = min(
                available,
                key=lambda item: (
                    branch_counts[item] / branch_targets[item],
                    (branch_indices.index(item) - chain - ordinal - candidate_index)
                    % len(branch_indices),
                ),
            )
            eligible_repeats = eligible_repeats_by_branch[branch_index]
            repeat_offset = (
                ordinal * 7
                + chain * 3
                + branch_counts[branch_index]
                + ordinal // len(branch_indices)
                + candidate_index * 5
                + (candidate_index * (chain + 1)) // 2
            ) % len(eligible_repeats)
            cru_repeat = eligible_repeats[repeat_offset]
            while (cru_repeat, branch_index) in used_by_chain[chain]:
                repeat_offset = (repeat_offset + 1) % len(eligible_repeats)
                cru_repeat = eligible_repeats[repeat_offset]
            used_by_chain[chain].add((cru_repeat, branch_index))
            cu_index = cru_repeat * cu_count_per_cru + branch_index
            x, y, z = _site_xy(chain, cu_index, chain_count)
            endpoints.append(
                {
                    "chain_index": chain,
                    "endpoint_ordinal_on_chain": ordinal,
                    "cru_repeat_index": cru_repeat,
                    "cu_index_in_cru": branch_index,
                    "cu_index_in_chain": cu_index,
                    "x_A_plan": x,
                    "y_A_plan": y,
                    "z_A_plan": z,
                }
            )
            branch_counts[branch_index] += 1
    return endpoints


def _balanced_pair_targets(
    chain_indices: list[int], crosslinks: int, *, candidate_index: int = 0
) -> list[tuple[int, int]]:
    chains = len(chain_indices)
    pair_cap = effective_dry2d_pair_cap(chains, crosslinks)
    pair_count = chains * (chains - 1) // 2
    base = crosslinks // pair_count
    extra_degree = 2 * crosslinks // chains - base * (chains - 1)
    # A circular regular graph apportions the extra links exactly. Odd
    # extra degree requires even chain count, so antipodes form a matching.
    counts = {}
    for i, chain_a in enumerate(chain_indices):
        for j in range(i + 1, chains):
            stride = min(j - i, chains - (j - i))
            extra = stride <= extra_degree // 2 or (
                extra_degree % 2 == 1 and 2 * stride == chains
            )
            counts[(chain_a, chain_indices[j])] = base + int(extra)
    if max(counts.values()) > pair_cap:
        raise ValueError("Pair target generation exceeded the effective pair cap")
    targets: list[tuple[int, int]] = []
    for round_index in range(max(counts.values(), default=0)):
        for pair in counts:
            if counts[pair] > round_index:
                targets.append(pair)
    if len(targets) != crosslinks:
        raise ValueError(f"Pair target generation produced {len(targets)} links, expected {crosslinks}")
    if targets:
        shift = candidate_index % len(targets)
        targets = targets[shift:] + targets[:shift]
    return targets


def _z_bin_from_plan(z_a: float, *, bins: int = 6) -> int:
    return max(0, min(bins - 1, int(round(float(z_a) / 0.15)) % bins))


def _raw_proxy_xyz(endpoint: dict[str, Any]) -> np.ndarray:
    cu_index = int(endpoint["cu_index_in_chain"])
    chain_index = int(endpoint["chain_index"])
    row_len = 30
    row = cu_index // row_len
    col = cu_index % row_len
    folded_col = col if row % 2 == 0 else row_len - 1 - col
    return np.array(
        [
            float(folded_col) * 3.4,
            float(chain_index) * 2.8 + float(row) * 3.4,
            float((row + 2 * chain_index) % 5) * 2.5,
        ],
        dtype=float,
    )


def _parse_gro_atoms_angstrom(path: Path) -> tuple[dict[int, dict[str, Any]], np.ndarray]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    atom_count = int(lines[1].strip())
    atoms_by_residue: dict[int, dict[str, Any]] = {}
    for line in lines[2 : 2 + atom_count]:
        residue_number = int(line[:5])
        residue_name = line[5:10].strip()
        atom_name = line[10:15].strip()
        atom_id = int(line[15:20])
        xyz = np.array(
            [
                float(line[20:28]) * 10.0,
                float(line[28:36]) * 10.0,
                float(line[36:44]) * 10.0,
            ],
            dtype=float,
        )
        entry = atoms_by_residue.setdefault(
            residue_number,
            {"residue_name": residue_name, "atoms": {}, "atom_ids": {}},
        )
        entry["atoms"][atom_name] = xyz
        entry["atom_ids"][atom_name] = atom_id
    box = np.array([float(value) * 10.0 for value in lines[-1].split()[:3]], dtype=float)
    return atoms_by_residue, box


def _write_z_reference_reimaged_gro(
    source: Path,
    reference: Path,
    output: Path,
) -> dict[str, Any]:
    """Place a dry2d structure in z with one global, nonperiodic translation."""

    source_lines = source.read_text(encoding="utf-8", errors="ignore").splitlines()
    reference_lines = reference.read_text(
        encoding="utf-8", errors="ignore"
    ).splitlines()
    atom_count = int(source_lines[1].strip())
    if int(reference_lines[1].strip()) != atom_count:
        raise ValueError("z-image reference and optimized GRO atom counts differ")
    source_box = [float(value) for value in source_lines[2 + atom_count].split()[:3]]
    reference_box = [
        float(value) for value in reference_lines[2 + atom_count].split()[:3]
    ]
    for source_line, reference_line in zip(
        source_lines[2 : 2 + atom_count],
        reference_lines[2 : 2 + atom_count],
    ):
        source_identity = (
            int(source_line[:5]),
            source_line[5:10].strip(),
            source_line[10:15].strip(),
            int(source_line[15:20]),
        )
        reference_identity = (
            int(reference_line[:5]),
            reference_line[5:10].strip(),
            reference_line[10:15].strip(),
            int(reference_line[15:20]),
        )
        if source_identity != reference_identity:
            raise ValueError(
                "z-image reference and optimized GRO atom ordering differs: "
                f"{source_identity} != {reference_identity}"
            )
    fixed = enforce_fixed_z_gro(
        source,
        output,
        target_height_nm=source_box[2],
    )
    return {
        **fixed,
        "policy": "direct_nonperiodic_z_global_centering",
        "source": str(source),
        "reference": str(reference),
        "output": str(output),
        "atom_count": atom_count,
        "original_box_z_nm": source_box[2],
        "reference_box_z_nm": reference_box[2],
        "reference_coordinates_used_for_z_imaging": False,
    }


def _first_dry_relaxed_source(
    package_dir: Path,
) -> tuple[
    dict[int, dict[str, Any]],
    np.ndarray,
    list[dict[str, str]],
    Path,
] | None:
    audit_path = package_dir / "first_dry_relaxation_audit.json"
    audit = read_json(audit_path) if audit_path.is_file() else {}
    bulk3d_mode = audit.get("geometry_mode") == "periodic_3d_bulk"
    recorded = audit.get("selection_structure") or audit.get("relaxed_structure")
    if recorded:
        try:
            gro = resolve_package_audit_path(package_dir, recorded)
        except ValueError:
            return None
    else:
        gro = package_dir / "first_dry_relaxation" / "first_dry_post_em.gro"
    inventory = package_dir / "uncrosslinked_dry_membrane" / "uncrosslinked_residue_inventory.csv"
    if not gro.is_file() or not inventory.is_file():
        return None
    coordinate_source = gro
    cleanup_audit_path = (
        package_dir
        / "cleanup_profiles"
        / "pre_crosslink_source"
        / "cleanup_loop_audit.json"
    )
    if cleanup_audit_path.is_file() and not bulk3d_mode:
        cleanup_audit = read_json(cleanup_audit_path)
        reference_name = cleanup_audit.get("post_make_dry_start_gro")
        reference = gro.parent / str(reference_name) if reference_name else None
        if cleanup_audit.get("accepted") and reference and reference.is_file():
            coordinate_source = package_dir / "pre_crosslink_source_z_canonical.gro"
            image_audit = _write_z_reference_reimaged_gro(
                gro,
                reference,
                coordinate_source,
            )
            write_json(
                package_dir / "pre_crosslink_source_z_canonical_audit.json",
                image_audit,
            )
    atoms_by_residue, box = _parse_gro_atoms_angstrom(coordinate_source)
    return atoms_by_residue, box, _read_csv(inventory), coordinate_source


def _branch_atom_by_residue(package_dir: Path) -> dict[str, str]:
    specbond = read_json(_specbond_endpoint_audit_path(package_dir))
    return {row["branch_residue"]: row["branch_atom"] for row in specbond["rules"]}


def _specbond_endpoint_audit_path(package_dir: Path) -> Path:
    legacy = package_dir / "cu_state_forcefield" / "cu_state_specbond_generation_audit.json"
    if legacy.is_file():
        return legacy
    generated = sorted(
        (package_dir / "generated_forcefield").glob(
            "*.ff/cu_state_specbond_generation_audit.json"
        )
    )
    if len(generated) != 1:
        raise FileNotFoundError(
            "Expected exactly one generated specbond endpoint audit; found "
            f"{len(generated)} under {package_dir / 'generated_forcefield'}"
        )
    return generated[0]


def _crosslinker_endpoint_contract(package_dir: Path) -> dict[str, dict[str, Any]]:
    """Resolve reaction endpoints from generated chemistry, never fixed atom names."""
    audit_path = _specbond_endpoint_audit_path(package_dir)
    specbond = read_json(audit_path)
    if not specbond.get("accepted_as_plan"):
        raise ValueError(f"Rejected specbond endpoint plan: {audit_path}")
    contract: dict[str, dict[str, Any]] = {}
    for side, role in (("A", "branch_A"), ("B", "branch_B")):
        rows = [row for row in specbond["rules"] if row.get("branch_project_role") == role]
        atoms = {str(row["linker_atom"]) for row in rows}
        distances = {round(float(row["target_distance_nm"]) * 10.0, 8) for row in rows}
        if len(atoms) != 1 or len(distances) != 1:
            raise ValueError(
                f"Ambiguous crosslinker endpoint contract for {role}: "
                f"atoms={sorted(atoms)} distances_A={sorted(distances)}"
            )
        contract[side] = {
            "project_role": role,
            "linker_atom": next(iter(atoms)),
            "target_distance_A": next(iter(distances)),
            "supporting_rule_count": len(rows),
        }
    if contract["A"]["linker_atom"] == contract["B"]["linker_atom"]:
        raise ValueError("Crosslinker A and B reaction endpoints must be distinct atoms")
    return contract


def _relaxed_endpoint_xyz_by_key(
    package_dir: Path,
    *,
    cus_per_chain: int,
    cu_count_per_cru: int,
) -> tuple[dict[tuple[int, int], np.ndarray], np.ndarray | None, str]:
    source = _first_dry_relaxed_source(package_dir)
    if source is None:
        return {}, None, "raw_proxy_no_first_dry_relaxed_source"
    atoms_by_residue, box, inventory, _coordinate_source = source
    branch_atom_by_residue = _branch_atom_by_residue(package_dir)
    endpoint_xyz: dict[tuple[int, int], np.ndarray] = {}
    missing: list[dict[str, Any]] = []
    for row in inventory:
        chain = int(row["chain_index"])
        cu_index = int(row["cu_index_in_chain"])
        cu_in_cru = int(row["cu_index_in_cru"])
        residue_number = int(row["residue_number"])
        if chain < 0 or cu_index < 0 or cu_in_cru >= cu_count_per_cru:
            continue
        branch_residue = state_to_gromacs_residue(f"CU{cu_in_cru}_BRANCH")
        branch_atom = branch_atom_by_residue.get(branch_residue)
        residue_atoms = atoms_by_residue.get(residue_number, {}).get("atoms", {})
        if branch_atom and branch_atom in residue_atoms:
            endpoint_xyz[(chain, cu_index)] = residue_atoms[branch_atom].copy()
        elif branch_atom:
            missing.append(
                {
                    "chain": chain,
                    "cu_index": cu_index,
                    "residue_number": residue_number,
                    "branch_residue": branch_residue,
                    "branch_atom": branch_atom,
                }
            )
    reason = "first_dry_relaxed_endpoint_coordinates"
    if missing:
        reason += f"_with_{len(missing)}_missing_branch_atoms"
    return endpoint_xyz, box, reason


def _endpoint_point(endpoint: dict[str, Any], endpoint_xyz: dict[tuple[int, int], np.ndarray] | None) -> np.ndarray:
    if endpoint_xyz:
        key = (int(endpoint["chain_index"]), int(endpoint["cu_index_in_chain"]))
        if key in endpoint_xyz:
            return endpoint_xyz[key]
    return _raw_proxy_xyz(endpoint)


def _xy_mic_delta(a: np.ndarray, b: np.ndarray, box: np.ndarray | None) -> np.ndarray:
    return mic_delta(a, b, box, dimensions="xy")


def _periodic_delta(
    a: np.ndarray,
    b: np.ndarray,
    box: np.ndarray | None,
    *,
    pbc_dimensions: str,
) -> np.ndarray:
    return mic_delta(a, b, box, dimensions=pbc_dimensions)


def _xy_pbc_no_z_distance(a: np.ndarray, b: np.ndarray, box: np.ndarray | None) -> float:
    return float(np.linalg.norm(_xy_mic_delta(a.copy(), b.copy(), box)))


def _pair_endpoints(
    endpoints: list[dict[str, Any]],
    crosslinks: int,
    *,
    cus_per_chain: int,
    candidate_index: int = 0,
    endpoint_xyz: dict[tuple[int, int], np.ndarray] | None = None,
    endpoint_box: np.ndarray | None = None,
    preferred_endpoint_distance_A: float = 34.6,
    min_endpoint_pair_distance_A: float = 20.0,
    max_endpoint_pair_distance_A: float = 60.0,
) -> list[dict[str, Any]]:
    if len(endpoints) != 2 * crosslinks:
        raise ValueError("Endpoint pairing requires exactly 2*crosslinks endpoints")
    by_chain: dict[int, list[dict[str, Any]]] = collections.defaultdict(list)
    for endpoint in endpoints:
        by_chain[int(endpoint["chain_index"])].append(endpoint)
    chain_indices = sorted(by_chain)
    per_chain_counts = {chain: len(rows) for chain, rows in by_chain.items()}
    if len(set(per_chain_counts.values())) != 1:
        raise ValueError(f"Endpoint pairing requires equal per-chain quotas: {per_chain_counts}")

    pair_targets = _balanced_pair_targets(
        chain_indices, crosslinks, candidate_index=candidate_index
    )
    available = {
        chain: sorted(
            rows,
            key=lambda row: (
                (row["cu_index_in_chain"] + candidate_index * (chain + 3)) % cus_per_chain,
                row["endpoint_ordinal_on_chain"],
            ),
        )
        for chain, rows in by_chain.items()
    }
    links: list[dict[str, Any]] = []
    min_selected_endpoint_separation_A = 6.0
    selected_endpoint_points: list[np.ndarray] = []

    def clears_selected_points(*points: np.ndarray) -> bool:
        for point in points:
            for selected_point in selected_endpoint_points:
                if (
                    _xy_pbc_no_z_distance(point, selected_point, endpoint_box)
                    < min_selected_endpoint_separation_A
                ):
                    return False
        return True

    for link_id, (first, second) in enumerate(pair_targets):
        if not available[first] or not available[second]:
            raise ValueError("Pair targets consumed more endpoints than available")
        best_indices = (0, 0)
        best_distance = float("inf")
        fallback_pair_indices = (0, 0)
        fallback_pair_distance = float("inf")
        fallback_indices = (0, 0)
        fallback_distance = float("inf")
        best_score = (float("inf"), float("inf"))
        fallback_pair_score = (float("inf"), float("inf"))
        for ia, trial_a in enumerate(available[first]):
            xyz_a = _endpoint_point(trial_a, endpoint_xyz)
            for ib, trial_b in enumerate(available[second]):
                xyz_b = _endpoint_point(trial_b, endpoint_xyz)
                distance = _xy_pbc_no_z_distance(xyz_a, xyz_b, endpoint_box)
                score = (abs(distance - preferred_endpoint_distance_A), distance)
                if distance < fallback_distance:
                    fallback_distance = distance
                    fallback_indices = (ia, ib)
                if distance < min_endpoint_pair_distance_A or distance > max_endpoint_pair_distance_A:
                    continue
                if score < fallback_pair_score:
                    fallback_pair_distance = distance
                    fallback_pair_indices = (ia, ib)
                    fallback_pair_score = score
                if not clears_selected_points(xyz_a, xyz_b):
                    continue
                if score < best_score:
                    best_distance = distance
                    best_indices = (ia, ib)
                    best_score = score
        if not math.isfinite(best_distance):
            best_indices = fallback_pair_indices if math.isfinite(fallback_pair_distance) else fallback_indices
        ia, ib = best_indices
        a = available[first].pop(ia)
        b = available[second].pop(ib)
        selected_endpoint_points.extend([_endpoint_point(a, endpoint_xyz), _endpoint_point(b, endpoint_xyz)])
        if a["chain_index"] == b["chain_index"]:
            raise ValueError("Internal planner produced an intra-chain crosslink")
        proxy_a = _endpoint_point(a, endpoint_xyz)
        proxy_b = _endpoint_point(b, endpoint_xyz)
        raw_delta = proxy_b - proxy_a
        pbc_delta = _xy_mic_delta(proxy_a.copy(), proxy_b.copy(), endpoint_box)
        za = _z_bin_from_plan(a["z_A_plan"])
        zb = _z_bin_from_plan(b["z_A_plan"])
        links.append(
            {
                "link_id": link_id,
                "chain_a": a["chain_index"],
                "cru_repeat_a": a["cru_repeat_index"],
                "cu_index_in_cru_a": a["cu_index_in_cru"],
                "cu_index_in_chain_a": a["cu_index_in_chain"],
                "chain_b": b["chain_index"],
                "cru_repeat_b": b["cru_repeat_index"],
                "cu_index_in_cru_b": b["cu_index_in_cru"],
                "cu_index_in_chain_b": b["cu_index_in_chain"],
                "interchain": True,
                "pbc_dimensions": "xy",
                "z_boundary_crosslink_allowed": False,
                "z_bin": min(za, zb),
                "endpoint_z_bin_a": za,
                "endpoint_z_bin_b": zb,
                "z_gap_A_plan": round(abs(float(pbc_delta[2])), 4),
                "xy_gap_A_plan": round(float(np.linalg.norm(pbc_delta[:2])), 4),
                "xy_pbc_endpoint_distance_A_plan": round(float(np.linalg.norm(pbc_delta)), 4),
                "direct_endpoint_distance_A_plan": round(float(np.linalg.norm(raw_delta)), 4),
                "preferred_endpoint_distance_A": preferred_endpoint_distance_A,
                "min_endpoint_pair_distance_A": min_endpoint_pair_distance_A,
                "max_endpoint_pair_distance_A": max_endpoint_pair_distance_A,
                "min_selected_endpoint_separation_A": min_selected_endpoint_separation_A,
                "pairing_policy": "all_chain_pairs_balanced_hard_gate_xy_pbc_relaxed_distance_window",
            }
        )
    if len(links) != crosslinks:
        raise ValueError(f"Endpoint pairing produced {len(links)} links, expected {crosslinks}")
    consumed = collections.Counter()
    for row in links:
        consumed[int(row["chain_a"])] += 1
        consumed[int(row["chain_b"])] += 1
    if consumed != collections.Counter(per_chain_counts):
        raise ValueError(f"Pairing did not consume exact chain endpoint quotas: {consumed} vs {per_chain_counts}")
    return links


def _all_eligible_endpoints(
    *,
    chain_count: int,
    cus_per_chain: int,
    cu_count_per_cru: int,
    branch_indices: list[int],
) -> list[dict[str, Any]]:
    endpoints: list[dict[str, Any]] = []
    ordinal_by_chain = collections.Counter()
    crus_per_chain = cus_per_chain // cu_count_per_cru
    for chain in range(chain_count):
        for cru_repeat in range(crus_per_chain):
            for branch_index in branch_indices:
                cu_index = cru_repeat * cu_count_per_cru + branch_index
                # START/END RTP states are capped chemical states, not the
                # parameterized interior branching state.  A reaction at an
                # absolute chain terminus must therefore be excluded unless a
                # future backend explicitly supplies terminal-branch states.
                if cu_index in {0, cus_per_chain - 1}:
                    continue
                x, y, z = _site_xy(chain, cu_index, chain_count)
                endpoints.append(
                    {
                        "chain_index": chain,
                        "endpoint_ordinal_on_chain": ordinal_by_chain[chain],
                        "cru_repeat_index": cru_repeat,
                        "cu_index_in_cru": branch_index,
                        "cu_index_in_chain": cu_index,
                        "x_A_plan": x,
                        "y_A_plan": y,
                        "z_A_plan": z,
                    }
                )
                ordinal_by_chain[chain] += 1
    return endpoints


def _select_links_from_all_eligible_endpoints(
    *,
    endpoints: list[dict[str, Any]],
    endpoint_xyz: dict[tuple[int, int], np.ndarray],
    endpoint_box: np.ndarray | None,
    crosslinks: int,
    chains: int,
    branch_indices: list[int],
    candidate_index: int,
    preferred_endpoint_distance_A: float = 34.6,
    min_endpoint_pair_distance_A: float = 20.0,
    max_endpoint_pair_distance_A: float = 60.0,
    max_pair_count: int = 5,
    min_pair_coverage: int = 40,
    min_partner_degree: int = 7,
    max_trials: int = 120,
    pool_per_pair: int = 2000,
) -> list[dict[str, Any]]:
    endpoint_count = 2 * crosslinks
    if endpoint_count % chains:
        raise ValueError("2*crosslinks must be divisible by chain count")
    chain_quota = endpoint_count // chains
    by_chain: dict[int, list[dict[str, Any]]] = collections.defaultdict(list)
    for endpoint in endpoints:
        key = (int(endpoint["chain_index"]), int(endpoint["cu_index_in_chain"]))
        if key in endpoint_xyz:
            by_chain[int(endpoint["chain_index"])].append(endpoint)
    candidates_by_pair: dict[tuple[int, int], list[dict[str, Any]]] = collections.defaultdict(list)
    for chain_a in range(chains):
        for chain_b in range(chain_a + 1, chains):
            for endpoint_a in by_chain.get(chain_a, []):
                xyz_a = _endpoint_point(endpoint_a, endpoint_xyz)
                for endpoint_b in by_chain.get(chain_b, []):
                    xyz_b = _endpoint_point(endpoint_b, endpoint_xyz)
                    delta = _xy_mic_delta(xyz_a.copy(), xyz_b.copy(), endpoint_box)
                    distance = float(np.linalg.norm(delta))
                    if distance < min_endpoint_pair_distance_A or distance > max_endpoint_pair_distance_A:
                        continue
                    candidates_by_pair[(chain_a, chain_b)].append(
                        {
                            "a": endpoint_a,
                            "b": endpoint_b,
                            "distance": distance,
                            "delta": delta,
                        }
                    )
            candidates_by_pair[(chain_a, chain_b)].sort(
                key=lambda row: (
                    abs(float(row["distance"]) - preferred_endpoint_distance_A),
                    float(row["distance"]),
                    int(row["a"]["cu_index_in_chain"]),
                    int(row["b"]["cu_index_in_chain"]),
                )
            )
            if pool_per_pair > 0:
                candidates_by_pair[(chain_a, chain_b)] = candidates_by_pair[(chain_a, chain_b)][:pool_per_pair]

    pair_capacities: dict[tuple[int, int], int] = {}
    for pair_key, pool in candidates_by_pair.items():
        used_a: set[tuple[int, int]] = set()
        used_b: set[tuple[int, int]] = set()
        capacity = 0
        for candidate in pool:
            a = candidate["a"]
            b = candidate["b"]
            key_a = (int(a["chain_index"]), int(a["cu_index_in_chain"]))
            key_b = (int(b["chain_index"]), int(b["cu_index_in_chain"]))
            if key_a in used_a or key_b in used_b:
                continue
            used_a.add(key_a)
            used_b.add(key_b)
            capacity += 1
            if capacity >= max_pair_count:
                break
        pair_capacities[pair_key] = capacity

    all_pairs = [(a, b) for a in range(chains) for b in range(a + 1, chains)]
    nonempty_pairs = [
        pair for pair in all_pairs if candidates_by_pair.get(pair) and pair_capacities.get(pair, 0) > 0
    ]
    if len(nonempty_pairs) < min_pair_coverage:
        raise ValueError(
            f"Only {len(nonempty_pairs)} chain pairs have candidates in the endpoint distance window; "
            f"need at least {min_pair_coverage}."
        )

    best_links: list[dict[str, Any]] = []
    best_key: tuple[Any, ...] | None = None
    rng = np.random.default_rng(729143 + 104729 * int(candidate_index))
    flat_candidates = [
        candidate
        for pair in all_pairs
        for candidate in candidates_by_pair.get(pair, [])
    ]
    if not flat_candidates:
        raise ValueError("No endpoint-pair candidates available")

    for trial in range(max_trials):
        used: set[tuple[int, int]] = set()
        chain_counts = collections.Counter()
        pair_counts = collections.Counter()
        branch_counts = collections.Counter()
        seq_counts = collections.Counter()
        partner_sets: dict[int, set[int]] = {chain: set() for chain in range(chains)}
        links: list[dict[str, Any]] = []
        target_pair_counts = collections.Counter()
        target_chain_counts = collections.Counter()
        target_partner_sets: dict[int, set[int]] = {chain: set() for chain in range(chains)}

        # Stage 1: build a feasible chain-pair count table before consuming
        # specific endpoints. Start from broad coverage, then densify under
        # per-chain quota and pair multiplicity limits.
        shuffled_pairs = list(nonempty_pairs)
        rng.shuffle(shuffled_pairs)
        for pair_key in shuffled_pairs:
            chain_a, chain_b = pair_key
            if target_chain_counts[chain_a] >= chain_quota or target_chain_counts[chain_b] >= chain_quota:
                continue
            target_pair_counts[pair_key] += 1
            target_chain_counts[chain_a] += 1
            target_chain_counts[chain_b] += 1
            target_partner_sets[chain_a].add(chain_b)
            target_partner_sets[chain_b].add(chain_a)

        while sum(target_pair_counts.values()) < crosslinks:
            best_pair = None
            best_pair_score = None
            for pair_key in nonempty_pairs:
                chain_a, chain_b = pair_key
                deficit_a = chain_quota - target_chain_counts[chain_a]
                deficit_b = chain_quota - target_chain_counts[chain_b]
                if deficit_a <= 0 or deficit_b <= 0:
                    continue
                if target_pair_counts[pair_key] >= min(max_pair_count, pair_capacities[pair_key]):
                    continue
                score = (
                    -6.0 * min(deficit_a, deficit_b)
                    -2.0 * (deficit_a + deficit_b)
                    + 0.35 * target_pair_counts[pair_key]
                    - 0.0002 * len(candidates_by_pair[pair_key])
                    + float(rng.uniform(0.0, 1.0))
                )
                if best_pair_score is None or score < best_pair_score:
                    best_pair_score = score
                    best_pair = pair_key
            if best_pair is None:
                break
            a_chain, b_chain = best_pair
            target_pair_counts[best_pair] += 1
            target_chain_counts[a_chain] += 1
            target_chain_counts[b_chain] += 1
            target_partner_sets[a_chain].add(b_chain)
            target_partner_sets[b_chain].add(a_chain)
        if (
            sum(target_pair_counts.values()) != crosslinks
            or any(target_chain_counts[chain] != chain_quota for chain in range(chains))
            or sum(1 for pair in nonempty_pairs if target_pair_counts[pair] > 0) < min_pair_coverage
            or min(len(target_partner_sets[chain]) for chain in range(chains)) < min_partner_degree
        ):
            continue

        target_slots: list[tuple[int, int]] = []
        for pair_key, count in target_pair_counts.items():
            target_slots.extend([pair_key] * count)
        target_slots.sort(
            key=lambda pair: (
                len(candidates_by_pair[pair]),
                target_pair_counts[pair],
                rng.uniform(0.0, 1.0),
            )
        )

        for pair_key in target_slots:
            chain_a, chain_b = pair_key
            best_choice = None
            best_score = None
            pool = candidates_by_pair[pair_key]
            start = (trial * 17 + len(links) * 7) % len(pool)
            for offset in range(len(pool)):
                candidate = pool[(start + offset) % len(pool)]
                a = candidate["a"]
                b = candidate["b"]
                key_a = (chain_a, int(a["cu_index_in_chain"]))
                key_b = (chain_b, int(b["cu_index_in_chain"]))
                if key_a in used or key_b in used:
                    continue
                seq_a = int(a["cu_index_in_chain"]) // 30
                seq_b = int(b["cu_index_in_chain"]) // 30
                branch_a = int(a["cu_index_in_cru"])
                branch_b = int(b["cu_index_in_cru"])
                score = (
                    abs(float(candidate["distance"]) - preferred_endpoint_distance_A)
                    + 0.10 * (branch_counts[branch_a] + branch_counts[branch_b])
                    + 0.35 * (seq_counts[(chain_a, seq_a)] + seq_counts[(chain_b, seq_b)])
                    + float(rng.uniform(0.0, 0.25))
                )
                if best_score is None or score < best_score:
                    best_score = score
                    best_choice = candidate
                if offset > 120 and best_choice is not None:
                    break
            if best_choice is None:
                break
            chosen = best_choice
            a = chosen["a"]
            b = chosen["b"]
            chain_a = int(a["chain_index"])
            chain_b = int(b["chain_index"])
            used.add((chain_a, int(a["cu_index_in_chain"])))
            used.add((chain_b, int(b["cu_index_in_chain"])))
            chain_counts[chain_a] += 1
            chain_counts[chain_b] += 1
            pair_counts[(chain_a, chain_b)] += 1
            partner_sets[chain_a].add(chain_b)
            partner_sets[chain_b].add(chain_a)
            branch_counts[int(a["cu_index_in_cru"])] += 1
            branch_counts[int(b["cu_index_in_cru"])] += 1
            seq_counts[(chain_a, int(a["cu_index_in_chain"]) // 30)] += 1
            seq_counts[(chain_b, int(b["cu_index_in_chain"]) // 30)] += 1
            links.append((a, b, chosen))
        coverage = sum(1 for pair in all_pairs if pair_counts[pair] > 0)
        valid = (
            len(links) == crosslinks
            and all(chain_counts[chain] == chain_quota for chain in range(chains))
            and coverage >= min_pair_coverage
            and min(len(partner_sets[chain]) for chain in range(chains)) >= min_partner_degree
            and max(pair_counts[pair] for pair in all_pairs) <= max_pair_count
        )
        score_key = (
            0 if valid else 1,
            -coverage,
            max(abs(chain_counts[chain] - chain_quota) for chain in range(chains)),
            max(pair_counts[pair] for pair in all_pairs),
            len(links),
        )
        if best_key is None or score_key < best_key:
            best_key = score_key
            best_links = links
        if valid:
            break
    if len(best_links) != crosslinks:
        raise ValueError(
            f"All-eligible endpoint selector produced {len(best_links)} links, expected {crosslinks}"
        )

    out: list[dict[str, Any]] = []
    for link_id, (a, b, candidate) in enumerate(best_links):
        chain_a = int(a["chain_index"])
        chain_b = int(b["chain_index"])
        delta = candidate["delta"]
        za = _z_bin_from_plan(a["z_A_plan"])
        zb = _z_bin_from_plan(b["z_A_plan"])
        out.append(
            {
                "link_id": link_id,
                "chain_a": chain_a,
                "cru_repeat_a": int(a["cru_repeat_index"]),
                "cu_index_in_cru_a": int(a["cu_index_in_cru"]),
                "cu_index_in_chain_a": int(a["cu_index_in_chain"]),
                "chain_b": chain_b,
                "cru_repeat_b": int(b["cru_repeat_index"]),
                "cu_index_in_cru_b": int(b["cu_index_in_cru"]),
                "cu_index_in_chain_b": int(b["cu_index_in_chain"]),
                "interchain": True,
                "pbc_dimensions": "xy",
                "z_boundary_crosslink_allowed": False,
                "z_bin": min(za, zb),
                "endpoint_z_bin_a": za,
                "endpoint_z_bin_b": zb,
                "z_gap_A_plan": round(abs(float(delta[2])), 4),
                "xy_gap_A_plan": round(float(np.linalg.norm(delta[:2])), 4),
                "xy_pbc_endpoint_distance_A_plan": round(float(candidate["distance"]), 4),
                "direct_endpoint_distance_A_plan": round(
                    float(
                        np.linalg.norm(
                            _endpoint_point(b, endpoint_xyz) - _endpoint_point(a, endpoint_xyz)
                        )
                    ),
                    4,
                ),
                "preferred_endpoint_distance_A": preferred_endpoint_distance_A,
                "min_endpoint_pair_distance_A": min_endpoint_pair_distance_A,
                "max_endpoint_pair_distance_A": max_endpoint_pair_distance_A,
                "min_selected_endpoint_separation_A": "",
                "pairing_policy": "all_eligible_hard_quota_xy_pbc_distance_window",
            }
        )
    return out


def _select_links_with_pinned_v5(
    package_dir: Path,
    *,
    endpoints: list[dict[str, Any]],
    endpoint_xyz: dict[tuple[int, int], np.ndarray],
    endpoint_box: np.ndarray,
    crosslinks: int,
    chains: int,
    cus_per_chain: int,
    ordered_cu_count: int,
    branch_indices: list[int],
    candidate_index: int,
    selector_distance_policy: str,
    selector_distance_window_A: tuple[float, float] = DEFAULT_SELECTOR_DISTANCE_WINDOW_A,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    precursor_names: list[str] = []
    attachment_by_precursor: dict[str, str] = {}
    product_by_precursor: dict[str, str] = {}
    branch_atom_by_product = _branch_atom_by_residue(package_dir)
    for branch_index in branch_indices:
        precursor = state_to_gromacs_residue(f"CU{branch_index}_NORMAL")
        product = state_to_gromacs_residue(f"CU{branch_index}_BRANCH")
        attachment = branch_atom_by_product.get(product)
        if not attachment:
            raise ValueError(
                f"No specbond attachment atom found for branch residue {product}"
            )
        if precursor in attachment_by_precursor and (
            attachment_by_precursor[precursor] != attachment
            or product_by_precursor[precursor] != product
        ):
            raise ValueError(
                f"Precursor residue {precursor} maps to inconsistent reaction states"
            )
        if precursor not in attachment_by_precursor:
            precursor_names.append(precursor)
        attachment_by_precursor[precursor] = attachment
        product_by_precursor[precursor] = product

    output_dir = (
        package_dir / "pinned_v5_selector" / f"candidate_{candidate_index:02d}"
    )
    relaxed_source = _first_dry_relaxed_source(package_dir)
    source_gro = (
        relaxed_source[3]
        if relaxed_source is not None
        else package_dir / "first_dry_relaxation" / "first_dry_post_em.gro"
    )
    endpoint_contract = _crosslinker_endpoint_contract(package_dir)
    v5_path = require_selector_runtime()
    site_definition = ReactionSiteDefinition(
        precursor_residue_names=tuple(precursor_names),
        product_residue_name="",
        attachment_atom_name="",
        cu_count_per_cru=ordered_cu_count,
        eligible_cu_indices=tuple(branch_indices),
        attachment_atom_by_precursor=tuple(sorted(attachment_by_precursor.items())),
        product_residue_by_precursor=tuple(sorted(product_by_precursor.items())),
    )
    _dry2d_selector_runtime_settings(selector_distance_policy)
    validate_selector_distance_window(selector_distance_window_A)
    lower_A, upper_A = selector_distance_window_A
    policies = ["window" if selector_distance_policy == "strict-window" else selector_distance_policy]
    if selector_distance_policy == "window":
        policies.append("topology_only_experimental")
    attempts: list[dict[str, Any]] = []
    selector_audit: dict[str, Any] | None = None
    selected_output_dir: Path | None = None
    effective_selector_distance_policy: str | None = None
    last_error: SelectorFailure | None = None
    for policy_index, policy in enumerate(policies):
        selector_settings = _dry2d_selector_runtime_settings(policy)
        attempt_dir = (
            output_dir
            if policy_index == 0
            else output_dir / "topology_only_fallback"
        )
        try:
            current_audit = run_v5_selector(
                gro_path=source_gro,
                output_dir=attempt_dir,
                v5_path=v5_path,
                chain_count=chains,
                residues_per_chain=cus_per_chain,
                site_definition=site_definition,
                config=V5SelectorConfig(
                    crosslinks=crosslinks,
                    max_pair_count=effective_dry2d_pair_cap(chains, crosslinks),
                    min_distance_A=lower_A,
                    max_distance_A=upper_A,
                    distance_policy=policy,
                    candidate_pool=int(selector_settings["candidate_pool"]),
                    distance_weight=float(selector_settings["distance_weight"]),
                    endpoint_wall_margin_A=DRY2D_XLINK_PLACEMENT_MARGIN_A,
                    endpoint_attachment_distance_a_A=float(
                        endpoint_contract["A"]["target_distance_A"]
                    ),
                    endpoint_attachment_distance_b_A=float(
                        endpoint_contract["B"]["target_distance_A"]
                    ),
                    seed=1009179 + 104729 * int(candidate_index),
                ),
            )
        except SelectorFailure as exc:
            audit_path = attempt_dir / "selector_audit.json"
            attempts.append(
                {
                    "policy": policy,
                    "accepted": False,
                    "output_dir": str(attempt_dir),
                    "selector_audit": str(audit_path) if audit_path.is_file() else None,
                    "failure_reason": exc.reason,
                    "error": str(exc),
                    "hard_gate_failures": exc.audit.get("hard_gate_failures", []),
                }
            )
            last_error = exc
            if exc.reason not in {
                "infeasible", "hard_gate_rejected", "candidate_window_empty",
                "endpoint_wall_rejected",
            }:
                break
            continue
        attempts.append(
            {
                "policy": policy,
                "accepted": True,
                "output_dir": str(attempt_dir),
                "selector_audit": str(attempt_dir / "selector_audit.json"),
                "hard_gate_failures": [],
            }
        )
        selector_audit = current_audit
        selected_output_dir = attempt_dir
        effective_selector_distance_policy = policy
        break
    resolution = {
        "created_at": utc_timestamp(),
        "accepted": selector_audit is not None,
        "requested_distance_policy": selector_distance_policy,
        "requested_distance_window_A": list(selector_distance_window_A),
        "effective_distance_policy": effective_selector_distance_policy,
        "automatic_topology_fallback_used": (
            selector_distance_policy == "window"
            and effective_selector_distance_policy == "topology_only_experimental"
        ),
        "solver_attempt_count": len(attempts),
        "attempts": attempts,
        "selected_output_dir": str(selected_output_dir) if selected_output_dir else None,
        "failure_reason": last_error.reason if selector_audit is None and last_error else None,
    }
    write_json(output_dir / "selector_resolution_audit.json", resolution)
    if selector_audit is None or selected_output_dir is None:
        if last_error is not None:
            raise last_error
        raise RuntimeError("dry2d selector resolution ended without an accepted attempt")
    selector_audit = {
        **selector_audit,
        "requested_distance_policy": selector_distance_policy,
        "effective_distance_policy": effective_selector_distance_policy,
        "selector_resolution": resolution,
    }
    selected_rows = _read_csv(selected_output_dir / "selected_pairs.csv")
    v5_rows = _read_csv(selected_output_dir / "xlink_selection_report.csv")
    if len(selected_rows) != len(v5_rows):
        raise ValueError("Pinned v5 selected-pair and spatial-report lengths differ")
    endpoint_by_key = {
        (int(row["chain_index"]), int(row["cu_index_in_chain"])): row
        for row in endpoints
    }
    links: list[dict[str, Any]] = []
    for selected, spatial in zip(selected_rows, v5_rows):
        chain_a = int(selected["chain_a"])
        chain_b = int(selected["chain_b"])
        cu_a = int(selected["sequence_index_a"])
        cu_b = int(selected["sequence_index_b"])
        a = endpoint_by_key[(chain_a, cu_a)]
        b = endpoint_by_key[(chain_b, cu_b)]
        xyz_a = endpoint_xyz[(chain_a, cu_a)]
        xyz_b = endpoint_xyz[(chain_b, cu_b)]
        delta = _xy_mic_delta(xyz_a.copy(), xyz_b.copy(), endpoint_box)
        links.append(
            {
                "link_id": int(selected["link_id"]),
                "chain_a": chain_a,
                "cru_repeat_a": cu_a // ordered_cu_count,
                "cu_index_in_cru_a": int(selected["cu_index_in_cru_a"]),
                "cu_index_in_chain_a": cu_a,
                "chain_b": chain_b,
                "cru_repeat_b": cu_b // ordered_cu_count,
                "cu_index_in_cru_b": int(selected["cu_index_in_cru_b"]),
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
                "xy_pbc_endpoint_distance_A_plan": float(np.linalg.norm(delta)),
                "direct_endpoint_distance_A_plan": round(float(np.linalg.norm(xyz_b - xyz_a)), 4),
                "preferred_endpoint_distance_A": (
                    "not_scored_topology_only"
                    if effective_selector_distance_policy == "topology_only_experimental"
                    else "v5_weighted_distance"
                ),
                "min_endpoint_pair_distance_A": (
                    0.0
                    if effective_selector_distance_policy == "topology_only_experimental"
                    else lower_A
                ),
                "max_endpoint_pair_distance_A": (
                    math.sqrt(
                        (0.5 * float(endpoint_box[0])) ** 2
                        + (0.5 * float(endpoint_box[1])) ** 2
                        + float(endpoint_box[2]) ** 2
                    )
                    if effective_selector_distance_policy == "topology_only_experimental"
                    else upper_A
                ),
                "min_selected_endpoint_separation_A": 4.0,
                "pairing_policy": (
                    "pinned_v5_topology_only_all_chain_pairs_experimental"
                    if effective_selector_distance_policy == "topology_only_experimental"
                    else "pinned_v5_metadata_driven_balanced_xy_only"
                ),
                "selector_distance_policy": effective_selector_distance_policy,
                "precursor_residue_a": selected["precursor_residue_a"],
                "product_residue_a": selected["product_residue_a"],
                "attachment_atom_a": selected["attachment_atom_a"],
                "precursor_residue_b": selected["precursor_residue_b"],
                "product_residue_b": selected["product_residue_b"],
                "attachment_atom_b": selected["attachment_atom_b"],
            }
        )
    return links, selector_audit


def _select_links_with_bulk3d(
    package_dir: Path,
    *,
    endpoints: list[dict[str, Any]],
    endpoint_xyz: dict[tuple[int, int], np.ndarray],
    endpoint_box: np.ndarray,
    crosslinks: int,
    chains: int,
    cus_per_chain: int,
    ordered_cu_count: int,
    branch_indices: list[int],
    candidate_index: int,
    strict_pair_cap: int | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    precursor_names: list[str] = []
    attachment_by_precursor: dict[str, str] = {}
    product_by_precursor: dict[str, str] = {}
    branch_atom_by_product = _branch_atom_by_residue(package_dir)
    for branch_index in branch_indices:
        precursor = state_to_gromacs_residue(f"CU{branch_index}_NORMAL")
        product = state_to_gromacs_residue(f"CU{branch_index}_BRANCH")
        attachment = branch_atom_by_product.get(product)
        if not attachment:
            raise ValueError(
                f"No specbond attachment atom found for branch residue {product}"
            )
        if precursor not in attachment_by_precursor:
            precursor_names.append(precursor)
        attachment_by_precursor[precursor] = attachment
        product_by_precursor[precursor] = product

    output_dir = package_dir / "bulk3d_selector" / f"candidate_{candidate_index:02d}"
    relaxed_source = _first_dry_relaxed_source(package_dir)
    source_gro = (
        relaxed_source[3]
        if relaxed_source is not None
        else package_dir / "first_dry_relaxation" / "first_dry_post_em.gro"
    )
    selector_audit = run_bulk3d_selector(
        gro_path=source_gro,
        output_dir=output_dir,
        chain_count=chains,
        residues_per_chain=cus_per_chain,
        site_definition=ReactionSiteDefinition(
            precursor_residue_names=tuple(precursor_names),
            product_residue_name="",
            attachment_atom_name="",
            cu_count_per_cru=ordered_cu_count,
            eligible_cu_indices=tuple(branch_indices),
            attachment_atom_by_precursor=tuple(
                sorted(attachment_by_precursor.items())
            ),
            product_residue_by_precursor=tuple(
                sorted(product_by_precursor.items())
            ),
        ),
        config=Bulk3DSelectorConfig(
            crosslinks=crosslinks,
            seed=731947 + 104729 * int(candidate_index),
            strict_pair_cap=strict_pair_cap,
        ),
    )
    selected_rows = _read_csv(output_dir / "selected_pairs.csv")
    endpoint_by_key = {
        (int(row["chain_index"]), int(row["cu_index_in_chain"])): row
        for row in endpoints
    }
    links: list[dict[str, Any]] = []
    for selected in selected_rows:
        chain_a = int(selected["chain_a"])
        chain_b = int(selected["chain_b"])
        cu_a = int(selected["sequence_index_a"])
        cu_b = int(selected["sequence_index_b"])
        a = endpoint_by_key[(chain_a, cu_a)]
        b = endpoint_by_key[(chain_b, cu_b)]
        xyz_a = endpoint_xyz[(chain_a, cu_a)]
        xyz_b = endpoint_xyz[(chain_b, cu_b)]
        delta = _periodic_delta(
            xyz_a, xyz_b, endpoint_box, pbc_dimensions="xyz"
        )
        z_bin_a = min(5, int(6.0 * (xyz_a[2] % endpoint_box[2]) / endpoint_box[2]))
        z_bin_b = min(5, int(6.0 * (xyz_b[2] % endpoint_box[2]) / endpoint_box[2]))
        links.append(
            {
                "link_id": int(selected["link_id"]),
                "chain_a": chain_a,
                "cru_repeat_a": cu_a // ordered_cu_count,
                "cu_index_in_cru_a": int(selected["cu_index_in_cru_a"]),
                "cu_index_in_chain_a": cu_a,
                "chain_b": chain_b,
                "cru_repeat_b": cu_b // ordered_cu_count,
                "cu_index_in_cru_b": int(selected["cu_index_in_cru_b"]),
                "cu_index_in_chain_b": cu_b,
                "interchain": True,
                "pbc_dimensions": "xyz",
                "z_boundary_crosslink_allowed": True,
                "z_bin": int(selected["spatial_bin_z"]),
                "endpoint_z_bin_a": z_bin_a,
                "endpoint_z_bin_b": z_bin_b,
                "spatial_bin_x": int(selected["spatial_bin_x"]),
                "spatial_bin_y": int(selected["spatial_bin_y"]),
                "spatial_bin_z": int(selected["spatial_bin_z"]),
                "center_x_A_plan": float(selected["center_x_A"]),
                "center_y_A_plan": float(selected["center_y_A"]),
                "center_z_A_plan": float(selected["center_z_A"]),
                "z_gap_A_plan": round(abs(float(delta[2])), 4),
                "xy_gap_A_plan": round(float(np.linalg.norm(delta[:2])), 4),
                "periodic_endpoint_distance_A_plan": round(
                    float(np.linalg.norm(delta)), 4
                ),
                "xy_pbc_endpoint_distance_A_plan": round(
                    float(np.linalg.norm(delta)), 4
                ),
                "direct_endpoint_distance_A_plan": round(
                    float(np.linalg.norm(xyz_b - xyz_a)), 4
                ),
                "preferred_endpoint_distance_A": 30.0,
                "min_endpoint_pair_distance_A": 10.0,
                "max_endpoint_pair_distance_A": 50.0,
                "min_selected_endpoint_separation_A": "3d_spatial_gate",
                "pairing_policy": "metadata_driven_balanced_periodic_3d",
                "precursor_residue_a": selected["precursor_residue_a"],
                "product_residue_a": selected["product_residue_a"],
                "attachment_atom_a": selected["attachment_atom_a"],
                "precursor_residue_b": selected["precursor_residue_b"],
                "product_residue_b": selected["product_residue_b"],
                "attachment_atom_b": selected["attachment_atom_b"],
            }
        )
    return links, selector_audit


def _selector_plan_provenance(
    package_dir: Path,
    *,
    chains: int,
    cus_per_chain: int,
    crosslinks: int,
    candidate_index: int,
    geometry_mode: str,
    pinned_v5_audit: dict[str, Any] | None,
    bulk3d_audit: dict[str, Any] | None,
    selector_distance_policy: str = "window",
    selector_distance_window_A: tuple[float, float] = DEFAULT_SELECTOR_DISTANCE_WINDOW_A,
    bulk3d_strict_pair_cap: int | None = None,
) -> dict[str, Any]:
    relaxed_source = _first_dry_relaxed_source(package_dir)
    source_gro = relaxed_source[3].resolve() if relaxed_source is not None else None
    selector_source = _current_selector_source(geometry_mode)
    output_hashes = {
        name: _sha256_file(package_dir / name)
        for name in (
            "crosslink_selection_report.csv",
            "membrane_endpoint_plan.csv",
            "crosslink_balance_summary.json",
            "crosslink_balance_summary.csv",
        )
    }
    engine_audit = bulk3d_audit if bulk3d_audit is not None else pinned_v5_audit
    return {
        "version": SELECTOR_PLAN_PROVENANCE_VERSION,
        "source_gro": (
            package_audit_path(package_dir, source_gro)
            if source_gro is not None
            else None
        ),
        "source_gro_sha256": (
            _sha256_file(source_gro) if source_gro is not None else None
        ),
        "selector_config": _selector_contract(
            chains=chains,
            cus_per_chain=cus_per_chain,
            crosslinks=crosslinks,
            candidate_index=candidate_index,
            geometry_mode=geometry_mode,
            selector_distance_policy=selector_distance_policy,
            selector_distance_window_A=selector_distance_window_A,
            bulk3d_strict_pair_cap=bulk3d_strict_pair_cap,
        ),
        "selector_implementation": str(selector_source),
        "selector_implementation_sha256": _sha256_file(selector_source),
        "selector_reference_sha256": (
            engine_audit.get("v5_reference_sha256") if engine_audit else None
        ),
        "output_sha256": output_hashes,
    }


def _selector_provenance_fingerprint(provenance: dict[str, Any]) -> str:
    """Match the persisted raw-build selector fingerprint contract."""

    payload = {
        "version": provenance.get("version"),
        "selector_config": provenance.get("selector_config"),
        "source_gro": provenance.get("source_gro"),
        "source_gro_sha256": provenance.get("source_gro_sha256"),
        "selector_implementation_sha256": provenance.get(
            "selector_implementation_sha256"
        ),
        "selector_reference_sha256": provenance.get(
            "selector_reference_sha256"
        ),
        "output_sha256": provenance.get("output_sha256"),
    }
    encoded = json.dumps(
        payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")
    return hashlib.sha256(encoded).hexdigest()


def write_membrane_plan(
    package_dir: Path,
    *,
    chains: int = 10,
    cus_per_chain: int = 150,
    crosslinks: int = 120,
    candidate_index: int = 0,
    geometry_mode: str = "dry_2d_membrane",
    selector_distance_policy: str = "window",
    selector_distance_window_A: tuple[float, float] = DEFAULT_SELECTOR_DISTANCE_WINDOW_A,
    bulk3d_strict_pair_cap: int | None = None,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    normalized = read_json(package_dir / "normalized_chemical_input.json")
    system_name = "unknown"
    chemical_audit = package_dir / "chemical_input_audit.json"
    if chemical_audit.exists():
        system_name = str(read_json(chemical_audit).get("name") or system_name)
    branch_indices = [int(index) for index in normalized["branching_indices"]]
    ordered_cu_count = len(normalized["ordered_CU"])
    if ordered_cu_count <= 0:
        raise ValueError("Membrane planner requires at least one CU per CRU")
    invalid_branch_indices = [
        index for index in branch_indices if index < 0 or index >= ordered_cu_count
    ]
    if invalid_branch_indices:
        raise ValueError(
            f"Branch indices outside zero-based CU range 0..{ordered_cu_count - 1}: "
            f"{invalid_branch_indices}"
        )

    architecture = normalized.get("architecture") or {}
    explicit_sequence = architecture.get("expanded_sequence") or []
    eligible_per_chain = (
        sum(int(row["cu_library_index"]) in branch_indices for row in explicit_sequence)
        if architecture.get("mode") != "legacy_single_cru" and explicit_sequence
        else (cus_per_chain // ordered_cu_count) * len(branch_indices)
    )
    pair_rules = (
        bulk3d_pair_contract(
            chains=chains,
            crosslinks=crosslinks,
            eligible_sites_per_chain=eligible_per_chain,
            strict_pair_cap=bulk3d_strict_pair_cap,
        )
        if geometry_mode == "periodic_3d_bulk"
        else None
    )

    endpoint_xyz, endpoint_box, endpoint_coordinate_source = _relaxed_endpoint_xyz_by_key(
        package_dir,
        cus_per_chain=cus_per_chain,
        cu_count_per_cru=ordered_cu_count,
    )
    pinned_v5_audit: dict[str, Any] | None = None
    bulk3d_audit: dict[str, Any] | None = None
    effective_selector_distance_policy = (
        "window" if geometry_mode == "periodic_3d_bulk" else selector_distance_policy
    )
    if endpoint_xyz and endpoint_box is not None:
        endpoints = _all_eligible_endpoints(
            chain_count=chains,
            cus_per_chain=cus_per_chain,
            cu_count_per_cru=ordered_cu_count,
            branch_indices=branch_indices,
        )
        if geometry_mode == "periodic_3d_bulk":
            links, bulk3d_audit = _select_links_with_bulk3d(
                package_dir,
                endpoints=endpoints,
                endpoint_xyz=endpoint_xyz,
                endpoint_box=endpoint_box,
                crosslinks=crosslinks,
                chains=chains,
                cus_per_chain=cus_per_chain,
                ordered_cu_count=ordered_cu_count,
                branch_indices=branch_indices,
                candidate_index=candidate_index,
                strict_pair_cap=bulk3d_strict_pair_cap,
            )
        else:
            links, pinned_v5_audit = _select_links_with_pinned_v5(
                package_dir,
                endpoints=endpoints,
                endpoint_xyz=endpoint_xyz,
                endpoint_box=endpoint_box,
                crosslinks=crosslinks,
                chains=chains,
                cus_per_chain=cus_per_chain,
                ordered_cu_count=ordered_cu_count,
                branch_indices=branch_indices,
                candidate_index=candidate_index,
                selector_distance_policy=selector_distance_policy,
                selector_distance_window_A=selector_distance_window_A,
            )
            effective_selector_distance_policy = str(
                pinned_v5_audit.get(
                    "effective_distance_policy", selector_distance_policy
                )
            )
    else:
        if geometry_mode == "periodic_3d_bulk":
            raise ValueError(
                "Periodic 3D crosslink selection requires an accepted relaxed "
                "uncrosslinked source with an orthorhombic xyz box; refusing the "
                "coordinate-free deterministic 2D fallback."
            )
        if selector_distance_policy == "strict-window" or (
            tuple(selector_distance_window_A) != DEFAULT_SELECTOR_DISTANCE_WINDOW_A
        ):
            raise SelectorFailure(
                "invalid_input", "a custom or strict selector window requires relaxed coordinates"
            )
        endpoints = _balanced_endpoints(
            chain_count=chains,
            cus_per_chain=cus_per_chain,
            cu_count_per_cru=ordered_cu_count,
            branch_indices=branch_indices,
            crosslinks=crosslinks,
            candidate_index=candidate_index,
        )
        links = _pair_endpoints(
            endpoints,
            crosslinks,
            cus_per_chain=cus_per_chain,
            candidate_index=candidate_index,
            endpoint_xyz=endpoint_xyz,
            endpoint_box=endpoint_box,
        )
    endpoint_rows: list[dict[str, Any]] = []
    for link in links:
        endpoint_rows.append(
            {
                "link_id": link["link_id"],
                "side": "A",
                "chain_index": link["chain_a"],
                "cru_repeat_index": link["cru_repeat_a"],
                "cu_index_in_cru": link["cu_index_in_cru_a"],
                "cu_index_in_chain": link["cu_index_in_chain_a"],
            }
        )
        endpoint_rows.append(
            {
                "link_id": link["link_id"],
                "side": "B",
                "chain_index": link["chain_b"],
                "cru_repeat_index": link["cru_repeat_b"],
                "cu_index_in_cru": link["cu_index_in_cru_b"],
                "cu_index_in_chain": link["cu_index_in_chain_b"],
            }
        )

    chain_counts = collections.Counter(row["chain_index"] for row in endpoint_rows)
    cu_counts = collections.Counter(row["cu_index_in_cru"] for row in endpoint_rows)
    pair_counts = collections.Counter(tuple(sorted((row["chain_a"], row["chain_b"]))) for row in links)
    all_chain_pairs = [
        (a, b) for a in range(chains) for b in range(a + 1, chains)
    ]
    partner_sets: dict[int, set[int]] = {chain: set() for chain in range(chains)}
    for a, b in pair_counts:
        if pair_counts[(a, b)] > 0:
            partner_sets[a].add(b)
            partner_sets[b].add(a)
    endpoint_z_counts = collections.Counter()
    xy_bin_counts = collections.Counter()
    sequence_bin_counts = collections.Counter()
    for row in links:
        endpoint_z_counts[int(row["endpoint_z_bin_a"])] += 1
        endpoint_z_counts[int(row["endpoint_z_bin_b"])] += 1
        if "xy_bin_x" in row and "xy_bin_y" in row:
            xy_bin_counts[(int(row["xy_bin_x"]), int(row["xy_bin_y"]))] += 1
        sequence_bin_counts[(int(row["chain_a"]), int(row["cu_index_in_chain_a"]) // 30)] += 1
        sequence_bin_counts[(int(row["chain_b"]), int(row["cu_index_in_chain_b"]) // 30)] += 1
    expected_per_chain = 2 * crosslinks // chains
    eligible_endpoints = chains * eligible_per_chain
    endpoint_fraction = (2 * crosslinks) / eligible_endpoints
    # The historical 40-pair/7-partner gates are the formal 10-chain target.
    # Keep those standards whenever they are feasible, but permit smaller
    # parameterized smoke systems to exercise topology/runtime gates.
    max_pair_coverage = min(len(all_chain_pairs), crosslinks)
    pair_coverage_target = (
        int(pair_rules["effective_pair_coverage"])
        if pair_rules is not None else min(40, max_pair_coverage)
    )
    max_partner_degree = min(chains - 1, expected_per_chain)
    partner_degree_target = (
        int(pair_rules["effective_partner_degree"])
        if pair_rules is not None else min(7, max_partner_degree)
    )
    pair_cap_target = (
        int(pair_rules["effective_pair_cap"]) if pair_rules
        else effective_dry2d_pair_cap(chains, crosslinks)
    )

    write_csv_rows(package_dir / "membrane_endpoint_plan.csv", endpoint_rows)
    write_csv_rows(package_dir / "crosslink_selection_report.csv", links)
    balance_rows: list[dict[str, Any]] = []
    for chain in range(chains):
        balance_rows.append({"metric": "chain_segments", "item": chain, "count": chain_counts[chain]})
        balance_rows.append(
            {
                "metric": "chain_partner_degree",
                "item": chain,
                "count": len(partner_sets[chain]),
            }
        )
    for pair in all_chain_pairs:
        balance_rows.append(
            {
                "metric": "chain_pair",
                "item": f"{pair[0]}-{pair[1]}",
                "count": pair_counts[pair],
            }
        )
    for z_bin in range(6):
        balance_rows.append(
            {"metric": "endpoint_z_bin", "item": z_bin, "count": endpoint_z_counts[z_bin]}
        )
    for (chain, seq_bin), count in sorted(sequence_bin_counts.items()):
        balance_rows.append(
            {"metric": "chain_sequence_bin", "item": f"{chain}:{seq_bin}", "count": count}
        )
    write_csv_rows(package_dir / "crosslink_balance_summary.csv", balance_rows)
    balance = {
        "created_at": utc_timestamp(),
        "system": system_name,
        "chains": chains,
        "cus_per_chain": cus_per_chain,
        "ordered_cu_count": ordered_cu_count,
        "crus_per_chain": cus_per_chain // ordered_cu_count,
        "branch_indices": branch_indices,
        "crosslinks": crosslinks,
        "candidate_index": candidate_index,
        "endpoint_count": len(endpoint_rows),
        "eligible_endpoint_count": eligible_endpoints,
        "endpoint_fraction": endpoint_fraction,
        "expected_endpoints_per_chain": expected_per_chain,
        "endpoints_per_chain": {str(k): chain_counts[k] for k in range(chains)},
        "endpoints_per_branch_index": {str(k): cu_counts[k] for k in branch_indices},
        "chain_pair_count": {"-".join(map(str, k)): v for k, v in sorted(pair_counts.items())},
        "chain_pair_coverage": sum(1 for pair in all_chain_pairs if pair_counts[pair] > 0),
        "chain_pair_coverage_target": pair_coverage_target,
        "chain_pair_max": max(pair_counts[pair] for pair in all_chain_pairs),
        "chain_pair_max_target": pair_cap_target,
        "pair_rule_contract": pair_rules,
        "min_partner_degree": min(len(partner_sets[chain]) for chain in range(chains)),
        "min_partner_degree_target": partner_degree_target,
        "endpoint_z_bin_counts": {str(k): endpoint_z_counts[k] for k in range(6)},
        "crosslink_xy_bin_counts": {
            f"{x}:{y}": xy_bin_counts[(x, y)] for x in range(5) for y in range(5)
        }
        if xy_bin_counts
        else {},
        "endpoint_coordinate_source": endpoint_coordinate_source,
        "relaxed_endpoint_coordinate_count": len(endpoint_xyz),
        "direct_endpoint_distance_A": {
            "min": min(float(row["direct_endpoint_distance_A_plan"]) for row in links),
            "max": max(float(row["direct_endpoint_distance_A_plan"]) for row in links),
            "mean": sum(float(row["direct_endpoint_distance_A_plan"]) for row in links) / len(links),
        },
        "xy_pbc_endpoint_distance_A": {
            "min": min(float(row["xy_pbc_endpoint_distance_A_plan"]) for row in links),
            "max": max(float(row["xy_pbc_endpoint_distance_A_plan"]) for row in links),
            "mean": sum(float(row["xy_pbc_endpoint_distance_A_plan"]) for row in links) / len(links),
        },
        "geometry_mode": geometry_mode,
        "pbc_dimensions": "xyz" if geometry_mode == "periodic_3d_bulk" else "xy",
        "z_boundary_crosslinks_allowed": geometry_mode == "periodic_3d_bulk",
        "all_links_interchain": all(row["interchain"] for row in links),
        "hard_chain_quota_passed": all(chain_counts[k] == expected_per_chain for k in range(chains)),
        "branch_index_balance_span": max(cu_counts.values()) - min(cu_counts.values()),
        "final_candidate_hard_gate_preview": {
            "exact_crosslink_count": len(links) == crosslinks,
            "chain_endpoint_cv_zero": all(chain_counts[k] == expected_per_chain for k in range(chains)),
            "chain_pair_coverage_ge_40": sum(1 for pair in all_chain_pairs if pair_counts[pair] > 0) >= 40,
            "min_partner_degree_ge_7": min(len(partner_sets[chain]) for chain in range(chains)) >= 7,
            "chain_pair_coverage_target": pair_coverage_target,
            "chain_pair_coverage_target_passed": (
                sum(1 for pair in all_chain_pairs if pair_counts[pair] > 0)
                >= pair_coverage_target
            ),
            "min_partner_degree_target": partner_degree_target,
            "min_partner_degree_target_passed": (
                min(len(partner_sets[chain]) for chain in range(chains))
                >= partner_degree_target
            ),
            "chain_pair_max_le_5": max(pair_counts[pair] for pair in all_chain_pairs) <= 5,
            "chain_pair_max_target": pair_cap_target,
            "chain_pair_max_target_passed": (
                max(pair_counts[pair] for pair in all_chain_pairs) <= pair_cap_target
            ),
            "distance_constraint_enforced": (
                geometry_mode == "periodic_3d_bulk"
                or effective_selector_distance_policy == "window"
            ),
            "xy_pbc_endpoint_distance_in_window": (
                True
                if (
                    geometry_mode != "periodic_3d_bulk"
                    and effective_selector_distance_policy
                    == "topology_only_experimental"
                )
                else (
                    min(float(row["xy_pbc_endpoint_distance_A_plan"]) for row in links)
                    >= min(float(row["min_endpoint_pair_distance_A"]) for row in links)
                    and max(float(row["xy_pbc_endpoint_distance_A_plan"]) for row in links)
                    <= max(float(row["max_endpoint_pair_distance_A"]) for row in links)
                )
            ),
        },
        "selector_engine": (
            "metadata_driven_balanced_periodic_3d"
            if bulk3d_audit is not None
            else (
                "pinned_v5_topology_only_all_chain_pairs_experimental"
                if effective_selector_distance_policy
                == "topology_only_experimental"
                else "pinned_v5_metadata_driven_balanced_xy_only"
            )
            if pinned_v5_audit is not None
            else "deterministic_plan_fallback"
        ),
        "pinned_v5_selector_audit": pinned_v5_audit,
        "selector_distance_policy_requested": selector_distance_policy,
        "selector_distance_policy_effective": effective_selector_distance_policy,
        "automatic_topology_fallback_used": bool(
            pinned_v5_audit
            and pinned_v5_audit.get("selector_resolution", {}).get(
                "automatic_topology_fallback_used"
            )
        ),
        "bulk3d_selector_audit": bulk3d_audit,
        "plan_only_not_all_atom": True,
    }
    write_json(package_dir / "crosslink_balance_summary.json", balance)
    plan_provenance = _selector_plan_provenance(
        package_dir,
        chains=chains,
        cus_per_chain=cus_per_chain,
        crosslinks=crosslinks,
        candidate_index=candidate_index,
        geometry_mode=geometry_mode,
        selector_distance_policy=selector_distance_policy,
        selector_distance_window_A=selector_distance_window_A,
        bulk3d_strict_pair_cap=bulk3d_strict_pair_cap,
        pinned_v5_audit=pinned_v5_audit,
        bulk3d_audit=bulk3d_audit,
    )

    audit = {
        "created_at": utc_timestamp(),
        "phase": (
            "cu_state_periodic_3d_bulk_plan"
            if geometry_mode == "periodic_3d_bulk"
            else "cu_state_2d_membrane_plan"
        ),
        "candidate_index": candidate_index,
        "accepted_as_selector_plan": (
            (pinned_v5_audit is None or bool(pinned_v5_audit.get("accepted")))
            and (bulk3d_audit is None or bool(bulk3d_audit.get("accepted")))
            and
            balance["all_links_interchain"]
            and balance["hard_chain_quota_passed"]
            and balance["chain_pair_coverage"] >= pair_coverage_target
            and balance["min_partner_degree"] >= partner_degree_target
            and balance["chain_pair_max"] <= pair_cap_target
            and len(links) == crosslinks
            and balance["final_candidate_hard_gate_preview"]["xy_pbc_endpoint_distance_in_window"]
        ),
        "full_all_atom_membrane_built": False,
        "reason_not_full_model": (
            "This audit verifies the 2D membrane crosslink selection plan only. "
            "CU-state all-atom coordinate assembly, RTP/force-field/specbond generation, "
            "pdb2gmx, cleanup loop, and final QC still require implementation."
        ),
        "selector_reference": "bundled pinned v5 selector: xy PBC, no z-boundary links, balanced selector/candidate audit",
        "selector_distance_policy": selector_distance_policy,
        "effective_selector_distance_policy": effective_selector_distance_policy,
        "selector_solver_attempt_count": int(
            (pinned_v5_audit or {})
            .get("selector_resolution", {})
            .get("solver_attempt_count", 1)
        ),
        "crosslink_selection_report": str(package_dir / "crosslink_selection_report.csv"),
        "endpoint_plan": str(package_dir / "membrane_endpoint_plan.csv"),
        "balance_summary": str(package_dir / "crosslink_balance_summary.json"),
        "balance_summary_csv": str(package_dir / "crosslink_balance_summary.csv"),
        "balance": balance,
        "plan_provenance": plan_provenance,
        "selector_invocation_count": 1,
        "selector_invocations_current_run": 1,
        "selector_lifetime_invocation_count": 1,
        "selector_reused": False,
        "reused_plan_path": None,
        "provenance_validation": {
            "accepted": True,
            "mode": "generated_in_current_process",
            "failures": [],
        },
    }
    write_json(package_dir / "membrane_build_audit.json", audit)
    return audit


def _revalidate_bulk3d_edges(
    package_dir: Path,
    plan: dict[str, Any],
    *,
    chains: int,
    cus_per_chain: int,
    crosslinks: int,
    strict_pair_cap: int | None,
) -> dict[str, Any]:
    inner = (plan.get("balance") or {}).get("bulk3d_selector_audit") or {}
    if inner.get("accepted") is not True:
        return {"accepted": False, "reason": "inner_selector_rejected"}
    try:
        normalized = read_json(package_dir / "normalized_chemical_input.json")
        cu_count = len(normalized["ordered_CU"])
        branch_indices = {int(index) for index in normalized["branching_indices"]}
        branches = len(branch_indices)
        architecture = normalized.get("architecture") or {}
        explicit_sequence = (
            architecture.get("expanded_sequence") or []
            if architecture.get("mode") != "legacy_single_cru" else []
        )
        eligible_per_chain = (
            sum(int(row["cu_library_index"]) in branch_indices for row in explicit_sequence)
            if architecture.get("mode") != "legacy_single_cru" and explicit_sequence
            else (cus_per_chain // cu_count) * branches
        )
        rules = bulk3d_pair_contract(
            chains=chains,
            crosslinks=crosslinks,
            eligible_sites_per_chain=eligible_per_chain,
            strict_pair_cap=strict_pair_cap,
        )
        xyz, box, _ = _relaxed_endpoint_xyz_by_key(
            package_dir, cus_per_chain=cus_per_chain, cu_count_per_cru=cu_count
        )
        rows = _read_csv(package_dir / "crosslink_selection_report.csv")
        if len(rows) != crosslinks or box is None:
            raise ValueError("crosslink count or source box mismatch")
        endpoints: set[tuple[int, int]] = set()
        counts: collections.Counter[int] = collections.Counter()
        pairs: collections.Counter[tuple[int, int]] = collections.Counter()
        partners = {chain: set() for chain in range(chains)}
        link_ids: set[int] = set()
        for row in rows:
            a, b = int(row["chain_a"]), int(row["chain_b"])
            if a == b or not (0 <= a < chains and 0 <= b < chains):
                raise ValueError("invalid chain pair")
            key_a = (a, int(row["cu_index_in_chain_a"]))
            key_b = (b, int(row["cu_index_in_chain_b"]))
            if key_a in endpoints or key_b in endpoints:
                raise ValueError("reused endpoint")
            if not (0 <= key_a[1] < cus_per_chain and 0 <= key_b[1] < cus_per_chain):
                raise ValueError("endpoint outside chain")
            if explicit_sequence:
                eligible_a = int(explicit_sequence[key_a[1]]["cu_library_index"]) in branch_indices
                eligible_b = int(explicit_sequence[key_b[1]]["cu_library_index"]) in branch_indices
            else:
                eligible_a = key_a[1] % cu_count in branch_indices
                eligible_b = key_b[1] % cu_count in branch_indices
            if not eligible_a or not eligible_b:
                raise ValueError("selected endpoint is not branch eligible")
            link_id = int(row["link_id"])
            if link_id in link_ids:
                raise ValueError("duplicate link ID")
            link_ids.add(link_id)
            endpoints.update((key_a, key_b))
            distance = float(np.linalg.norm(_periodic_delta(xyz[key_a], xyz[key_b], box, pbc_dimensions="xyz")))
            if not (10.0 - 0.01 <= distance <= 50.0 + 0.01):
                raise ValueError("periodic endpoint distance outside window")
            if abs(distance - float(row["periodic_endpoint_distance_A_plan"])) > 0.01:
                raise ValueError("recorded endpoint distance mismatch")
            counts.update((a, b))
            pair = tuple(sorted((a, b)))
            pairs[pair] += 1
            partners[a].add(b)
            partners[b].add(a)
        if (
            len(endpoints) != 2 * crosslinks
            or any(counts[chain] != rules["endpoints_per_chain"] for chain in range(chains))
            or len(pairs) < rules["effective_pair_coverage"]
            or max(pairs.values(), default=0) > rules["effective_pair_cap"]
            or any(len(partners[chain]) < rules["effective_partner_degree"] for chain in range(chains))
        ):
            raise ValueError("current bulk3d topology gates failed")
    except (IndexError, KeyError, OSError, TypeError, ValueError, ZeroDivisionError) as exc:
        return {"accepted": False, "reason": str(exc)}
    return {"accepted": True, "reason": "source_coordinates_and_edges_revalidated", "pair_rule_contract": rules}


def validate_membrane_plan(
    package_dir: Path,
    plan: dict[str, Any],
    *,
    chains: int,
    cus_per_chain: int,
    crosslinks: int,
    candidate_index: int,
    geometry_mode: str,
    selector_distance_policy: str = "window",
    selector_distance_window_A: tuple[float, float] = DEFAULT_SELECTOR_DISTANCE_WINDOW_A,
    bulk3d_strict_pair_cap: int | None = None,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    provenance = plan.get("plan_provenance") or {}
    expected_contract = _selector_contract(
        chains=chains,
        cus_per_chain=cus_per_chain,
        crosslinks=crosslinks,
        candidate_index=candidate_index,
        geometry_mode=geometry_mode,
        selector_distance_policy=selector_distance_policy,
        selector_distance_window_A=selector_distance_window_A,
        bulk3d_strict_pair_cap=bulk3d_strict_pair_cap,
    )
    relaxed_source = _first_dry_relaxed_source(package_dir)
    source_gro = relaxed_source[3].resolve() if relaxed_source is not None else None
    selector_source = _current_selector_source(geometry_mode)
    recorded_source = provenance.get("source_gro")
    resolved_recorded_source: Path | None = None
    if recorded_source not in (None, ""):
        try:
            resolved_recorded_source = resolve_package_audit_path(
                package_dir, recorded_source
            )
        except ValueError:
            resolved_recorded_source = None
    checks: dict[str, bool] = {
        "provenance_version": provenance.get("version")
        == SELECTOR_PLAN_PROVENANCE_VERSION,
        "selector_config": provenance.get("selector_config") == expected_contract,
        "source_gro_path": resolved_recorded_source == source_gro,
        "source_gro_sha256": provenance.get("source_gro_sha256")
        == (_sha256_file(source_gro) if source_gro is not None else None),
        "selector_implementation_sha256": provenance.get(
            "selector_implementation_sha256"
        )
        == _sha256_file(selector_source),
    }
    if geometry_mode != "periodic_3d_bulk":
        checks["selector_reference_sha256"] = provenance.get(
            "selector_reference_sha256"
        ) == _sha256_file(require_selector_runtime())
    recorded_hashes = provenance.get("output_sha256") or {}
    for name in (
        "crosslink_selection_report.csv",
        "membrane_endpoint_plan.csv",
        "crosslink_balance_summary.json",
        "crosslink_balance_summary.csv",
    ):
        path = package_dir / name
        checks[f"output_sha256:{name}"] = bool(
            path.is_file()
            and recorded_hashes.get(name) == _sha256_file(path)
        )
    if geometry_mode == "periodic_3d_bulk":
        summary_path = package_dir / "crosslink_balance_summary.json"
        checks["balance_summary_matches_plan"] = bool(
            summary_path.is_file()
            and plan.get("balance") == read_json(summary_path)
        )
    plan_accepted = bool(plan.get("accepted_as_selector_plan"))
    fresh_bulk: dict[str, Any] | None = None
    if geometry_mode == "periodic_3d_bulk" and (
        not plan_accepted or not checks["selector_implementation_sha256"]
    ):
        fresh_bulk = _revalidate_bulk3d_edges(
            package_dir, plan, chains=chains, cus_per_chain=cus_per_chain,
            crosslinks=crosslinks, strict_pair_cap=bulk3d_strict_pair_cap,
        )
        if fresh_bulk["accepted"]:
            checks["selector_implementation_sha256"] = True
            plan_accepted = True
    checks["accepted_as_selector_plan"] = plan_accepted
    failures = [name for name, passed in checks.items() if not passed]
    source_failures = [
        name for name in failures
        if name not in {"accepted_as_selector_plan", "selector_implementation_sha256"}
    ]
    failure_category = (
        "source_or_output_provenance_mismatch" if source_failures
        else "inner_selector_rejected"
        if fresh_bulk and fresh_bulk.get("reason") == "inner_selector_rejected"
        else "topology_or_geometry_plan_acceptance_failed"
        if "accepted_as_selector_plan" in failures
        else "selector_implementation_changed"
        if failures else None
    )
    return {
        "accepted": not failures,
        "failure_category": failure_category,
        "bulk3d_fresh_edge_validation": fresh_bulk,
        "rule_migration_required": bool(fresh_bulk and fresh_bulk["accepted"]),
        "version": SELECTOR_PLAN_PROVENANCE_VERSION,
        "checks": checks,
        "failures": failures,
        "expected_selector_config": expected_contract,
        "recorded_selector_config": provenance.get("selector_config"),
        "source_gro": str(source_gro) if source_gro is not None else None,
        "recorded_source_gro": recorded_source,
        "resolved_recorded_source_gro": (
            str(resolved_recorded_source)
            if resolved_recorded_source is not None
            else None
        ),
        "source_gro_path_migration_required": bool(
            source_gro is not None
            and resolved_recorded_source == source_gro
            and recorded_source != package_audit_path(package_dir, source_gro)
        ),
    }


def resolve_membrane_plan(
    package_dir: Path,
    *,
    chains: int = 10,
    cus_per_chain: int = 150,
    crosslinks: int = 120,
    candidate_index: int = 0,
    geometry_mode: str = "dry_2d_membrane",
    selector_distance_policy: str = "window",
    selector_distance_window_A: tuple[float, float] = DEFAULT_SELECTOR_DISTANCE_WINDOW_A,
    bulk3d_strict_pair_cap: int | None = None,
) -> dict[str, Any]:
    """Reuse one fully validated selector plan or generate it exactly once."""

    package_dir = package_dir.resolve()
    plan_path = package_dir / "membrane_build_audit.json"
    previous_validation: dict[str, Any] | None = None
    if plan_path.is_file():
        existing = read_json(plan_path)
        previous_validation = validate_membrane_plan(
            package_dir,
            existing,
            chains=chains,
            cus_per_chain=cus_per_chain,
            crosslinks=crosslinks,
            candidate_index=candidate_index,
            geometry_mode=geometry_mode,
            selector_distance_policy=selector_distance_policy,
            selector_distance_window_A=selector_distance_window_A,
            bulk3d_strict_pair_cap=bulk3d_strict_pair_cap,
        )
        if previous_validation["accepted"]:
            previous_provenance = dict(existing.get("plan_provenance") or {})
            migrated_provenance = dict(previous_provenance)
            migration_required = bool(
                previous_validation.get("source_gro_path_migration_required")
            )
            rule_migration = bool(previous_validation.get("rule_migration_required"))
            legacy_fingerprint = (
                _selector_provenance_fingerprint(previous_provenance)
                if migration_required or rule_migration
                else None
            )
            if migration_required:
                current_source = Path(str(previous_validation["source_gro"]))
                migrated_provenance["source_gro"] = package_audit_path(
                    package_dir, current_source
                )
            if rule_migration:
                migrated_provenance["selector_implementation_sha256"] = _sha256_file(
                    _current_selector_source(geometry_mode)
                )
            migration_detail = {
                "applied": migration_required or rule_migration,
                "field": "plan_provenance.source_gro",
                "from": previous_validation.get("recorded_source_gro"),
                "to": migrated_provenance.get("source_gro"),
            }
            if rule_migration:
                migration_detail["bulk3d_rule_migration"] = previous_validation.get(
                    "bulk3d_fresh_edge_validation"
                )
            resolved = {
                **existing,
                "accepted_as_selector_plan": True,
                "plan_provenance": migrated_provenance,
                "legacy_selector_plan_fingerprint": legacy_fingerprint,
                "selector_invocation_count": 1,
                "selector_invocations_current_run": 0,
                "selector_lifetime_invocation_count": 1,
                "selector_reused": True,
                "reused_plan_path": str(plan_path),
                "provenance_validation": previous_validation,
                "provenance_migration": migration_detail,
            }
            write_json(plan_path, resolved)
            write_json(
                package_dir / "membrane_plan_resolution_audit.json",
                {
                    "created_at": utc_timestamp(),
                    "accepted": True,
                    "selector_invocation_count": 1,
                    "selector_invocations_current_run": 0,
                    "selector_lifetime_invocation_count": 1,
                    "selector_reused": True,
                    "reused_plan_path": str(plan_path),
                    "provenance_validation": previous_validation,
                    "provenance_migration": resolved["provenance_migration"],
                },
            )
            return resolved

    generated = write_membrane_plan(
        package_dir,
        chains=chains,
        cus_per_chain=cus_per_chain,
        crosslinks=crosslinks,
        candidate_index=candidate_index,
        geometry_mode=geometry_mode,
        selector_distance_policy=selector_distance_policy,
        selector_distance_window_A=selector_distance_window_A,
        bulk3d_strict_pair_cap=bulk3d_strict_pair_cap,
    )
    validation = validate_membrane_plan(
        package_dir,
        generated,
        chains=chains,
        cus_per_chain=cus_per_chain,
        crosslinks=crosslinks,
        candidate_index=candidate_index,
        geometry_mode=geometry_mode,
        selector_distance_policy=selector_distance_policy,
        selector_distance_window_A=selector_distance_window_A,
        bulk3d_strict_pair_cap=bulk3d_strict_pair_cap,
    )
    if not validation["accepted"]:
        category = validation["failure_category"]
        write_json(
            package_dir / "membrane_plan_resolution_audit.json",
            {
                "created_at": utc_timestamp(),
                "accepted": False,
                "failure_category": category,
                "validation": validation,
                "previous_validation": previous_validation,
            },
        )
        raise ValueError(
            f"Generated selector plan failed {category}: "
            + ", ".join(validation["failures"])
        )
    generated.update(
        {
            "selector_invocation_count": 1,
            "selector_invocations_current_run": 1,
            "selector_lifetime_invocation_count": 1,
            "selector_reused": False,
            "reused_plan_path": None,
            "provenance_validation": validation,
        }
    )
    write_json(plan_path, generated)
    write_json(
        package_dir / "membrane_plan_resolution_audit.json",
        {
            "created_at": utc_timestamp(),
            "accepted": True,
            "selector_invocation_count": 1,
            "selector_invocations_current_run": 1,
            "selector_lifetime_invocation_count": 1,
            "selector_reused": False,
            "reused_plan_path": None,
            "provenance_validation": validation,
            "rejected_existing_plan_validation": previous_validation,
        },
    )
    return generated


def _rotation_from_vectors(source: np.ndarray, target: np.ndarray) -> np.ndarray:
    source = source / np.linalg.norm(source)
    target = target / np.linalg.norm(target)
    cross = np.cross(source, target)
    dot = float(np.clip(np.dot(source, target), -1.0, 1.0))
    if np.linalg.norm(cross) < 1.0e-12:
        if dot > 0:
            return np.eye(3)
        trial = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(source, trial)) > 0.9:
            trial = np.array([0.0, 1.0, 0.0])
        axis = np.cross(source, trial)
        axis /= np.linalg.norm(axis)
        return 2.0 * np.outer(axis, axis) - np.eye(3)
    skew = np.array(
        [
            [0.0, -cross[2], cross[1]],
            [cross[2], 0.0, -cross[0]],
            [-cross[1], cross[0], 0.0],
        ]
    )
    return np.eye(3) + skew + skew @ skew * ((1.0 - dot) / np.dot(cross, cross))


def _rotation_about_axis(axis: np.ndarray, angle_rad: float) -> np.ndarray:
    """Return a right-handed rotation matrix around an axis through the origin."""

    axis = np.asarray(axis, dtype=float)
    norm = float(np.linalg.norm(axis))
    if norm <= 1.0e-12:
        raise ValueError("Cannot rotate a crosslinker around a degenerate endpoint axis")
    x, y, z = axis / norm
    cosine = math.cos(angle_rad)
    sine = math.sin(angle_rad)
    one_minus_cosine = 1.0 - cosine
    return np.array(
        [
            [
                cosine + x * x * one_minus_cosine,
                x * y * one_minus_cosine - z * sine,
                x * z * one_minus_cosine + y * sine,
            ],
            [
                y * x * one_minus_cosine + z * sine,
                cosine + y * y * one_minus_cosine,
                y * z * one_minus_cosine - x * sine,
            ],
            [
                z * x * one_minus_cosine - y * sine,
                z * y * one_minus_cosine + x * sine,
                cosine + z * z * one_minus_cosine,
            ],
        ],
        dtype=float,
    )


def _orient_crosslinker_about_endpoint_axis(
    fitted: dict[str, np.ndarray],
    endpoint_names: tuple[str, str],
    *,
    box_z_A: float | None,
    existing_points_A: np.ndarray | None = None,
    z_margin_A: float = DRY2D_XLINK_PLACEMENT_MARGIN_A,
    coarse_step_deg: int = 10,
    fine_step_deg: int = 1,
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Choose a rigid axial rotation without moving either linker endpoint."""

    names = list(fitted)
    endpoint_a, endpoint_b = endpoint_names
    origin = np.asarray(fitted[endpoint_a], dtype=float)
    axis = np.asarray(fitted[endpoint_b], dtype=float) - origin
    axis_length = float(np.linalg.norm(axis))
    if axis_length <= 1.0e-12:
        raise ValueError("Cannot orient a crosslinker with degenerate endpoints")
    axis /= axis_length
    coordinates = np.array([fitted[name] for name in names], dtype=float)
    relative = coordinates - origin
    nonendpoint_indices = [
        index for index, name in enumerate(names) if name not in endpoint_names
    ]
    existing = (
        np.asarray(existing_points_A, dtype=float)
        if existing_points_A is not None and np.asarray(existing_points_A).size
        else np.empty((0, 3), dtype=float)
    )
    collision_cell_A = 1.0
    collision_cells: dict[tuple[int, int, int], list[np.ndarray]] = (
        collections.defaultdict(list)
    )
    for point in existing:
        cell = tuple(int(math.floor(float(value) / collision_cell_A)) for value in point)
        collision_cells[cell].append(point)
    lower = z_margin_A if box_z_A is not None else -math.inf
    upper = float(box_z_A) - z_margin_A if box_z_A is not None else math.inf
    if upper < lower:
        raise ValueError(
            f"Crosslinker z margin {z_margin_A:.3f} A is incompatible with "
            f"box height {float(box_z_A):.3f} A"
        )

    def evaluate(angle_deg: float) -> tuple[tuple[Any, ...], np.ndarray, dict[str, Any]]:
        rotation = _rotation_about_axis(axis, math.radians(angle_deg))
        trial = origin + relative @ rotation.T
        below = np.maximum(lower - trial[:, 2], 0.0)
        above = np.maximum(trial[:, 2] - upper, 0.0)
        overflow = below + above
        out_count = int(np.count_nonzero(overflow > 1.0e-9))
        max_overflow = float(overflow.max(initial=0.0))
        overlap_count = 0
        minimum_clearance = math.inf
        if collision_cells and nonendpoint_indices:
            probe = trial[nonendpoint_indices]
            minima: list[float] = []
            for point in probe:
                cell = tuple(
                    int(math.floor(float(value) / collision_cell_A))
                    for value in point
                )
                neighbors = [
                    candidate
                    for dx in (-1, 0, 1)
                    for dy in (-1, 0, 1)
                    for dz in (-1, 0, 1)
                    for candidate in collision_cells.get(
                        (cell[0] + dx, cell[1] + dy, cell[2] + dz), ()
                    )
                ]
                if neighbors:
                    minima.append(
                        float(
                            np.linalg.norm(
                                np.asarray(neighbors, dtype=float) - point, axis=1
                            ).min()
                        )
                    )
            if minima:
                overlap_count = sum(distance < 0.8 for distance in minima)
                minimum_clearance = min(minima)
        score = (
            out_count,
            round(max_overflow, 12),
            overlap_count,
            -minimum_clearance,
            round(angle_deg % 360.0, 12),
        )
        return score, trial, {
            "angle_deg": float(angle_deg % 360.0),
            "z_out_of_bounds_atom_count": out_count,
            "maximum_z_overflow_A": max_overflow,
            "severe_overlap_count_below_0_8_A": overlap_count,
            "minimum_nonendpoint_clearance_A": (
                minimum_clearance if math.isfinite(minimum_clearance) else None
            ),
            "z_min_A": float(trial[:, 2].min()),
            "z_max_A": float(trial[:, 2].max()),
        }

    coarse_angles = list(range(0, 360, coarse_step_deg))
    coarse = min(
        (evaluate(float(angle)) for angle in coarse_angles), key=lambda row: row[0]
    )
    coarse_angle = float(coarse[2]["angle_deg"])
    fine_angles = {
        (coarse_angle + offset) % 360.0
        for offset in range(-coarse_step_deg, coarse_step_deg + 1, fine_step_deg)
    }
    best = min((evaluate(angle) for angle in sorted(fine_angles)), key=lambda row: row[0])
    _score, selected, metrics = best
    oriented = {name: selected[index] for index, name in enumerate(names)}
    endpoint_displacement = max(
        float(np.linalg.norm(oriented[name] - fitted[name])) for name in endpoint_names
    )
    metrics.update(
        {
            "policy_version": CROSSLINKER_AXIS_ORIENTATION_POLICY_VERSION,
            "method": "rigid_endpoint_axis_rotation_coarse_then_fine",
            "coarse_step_deg": coarse_step_deg,
            "fine_step_deg": fine_step_deg,
            "angles_evaluated": len(coarse_angles) + len(fine_angles),
            "box_z_A": box_z_A,
            "z_margin_A": z_margin_A if box_z_A is not None else None,
            "z_bounds_satisfied": metrics["z_out_of_bounds_atom_count"] == 0,
            "endpoint_max_displacement_A": endpoint_displacement,
        }
    )
    return oriented, metrics


def _classify_crosslinker_initialization(
    linker_template: dict[str, np.ndarray],
    linker_bonds: list[tuple[str, str, float | str]],
    linker_elements: dict[str, str],
    endpoint_names: tuple[str, str],
) -> dict[str, Any]:
    """Classify a chemically valid linker without judging initial distortion."""

    template_atoms = set(linker_template)
    heavy_atoms = {
        name
        for name, element in linker_elements.items()
        if name in template_atoms and element.upper() != "H"
    }
    heavy_edges: list[tuple[str, str, float | str]] = [
        (atom_a, atom_b, _canonical_graph_bond_order(order))
        for atom_a, atom_b, order in linker_bonds
        if atom_a in heavy_atoms and atom_b in heavy_atoms
    ]
    reasons: list[str] = []
    if not template_atoms:
        reasons.append("linker_template_is_empty")
    if any(endpoint not in template_atoms for endpoint in endpoint_names):
        reasons.append("endpoint_missing_from_linker_template")
    if any(endpoint not in heavy_atoms for endpoint in endpoint_names):
        reasons.append("endpoint_is_not_a_heavy_atom")
    if any(
        np.asarray(coordinate, dtype=float).shape != (3,)
        or not np.all(np.isfinite(np.asarray(coordinate, dtype=float)))
        for coordinate in linker_template.values()
    ):
        reasons.append("linker_template_contains_nonfinite_or_invalid_coordinates")
    unknown_bond_atoms = sorted(
        {
            atom
            for atom_a, atom_b, _order in linker_bonds
            for atom in (atom_a, atom_b)
            if atom not in template_atoms
        }
    )
    if unknown_bond_atoms:
        reasons.append("linker_bond_references_unknown_atom")
    if not linker_bonds:
        reasons.append("linker_has_no_covalent_bonds")

    adjacency: dict[str, set[str]] = {name: set() for name in template_atoms}
    for atom_a, atom_b, _order in linker_bonds:
        if atom_a not in adjacency or atom_b not in adjacency:
            continue
        adjacency[atom_a].add(atom_b)
        adjacency[atom_b].add(atom_a)
    visited: set[str] = set()
    if endpoint_names[0] in adjacency:
        queue = collections.deque([endpoint_names[0]])
        visited.add(endpoint_names[0])
        while queue:
            current = queue.popleft()
            for neighbor in sorted(adjacency[current]):
                if neighbor not in visited:
                    visited.add(neighbor)
                    queue.append(neighbor)
    if visited != template_atoms:
        reasons.append("linker_covalent_graph_is_disconnected")

    path_bond_count: int | None = None
    path_atoms: list[str] = []
    contour_length_A: float | None = None
    if endpoint_names[0] in adjacency and endpoint_names[1] in visited:
        distances = {endpoint_names[0]: 0}
        parents: dict[str, str] = {}
        queue = collections.deque([endpoint_names[0]])
        while queue:
            current = queue.popleft()
            if current == endpoint_names[1]:
                break
            for neighbor in sorted(adjacency[current]):
                if neighbor not in distances:
                    distances[neighbor] = distances[current] + 1
                    parents[neighbor] = current
                    queue.append(neighbor)
        path_bond_count = distances.get(endpoint_names[1])
        if path_bond_count is None:
            reasons.append("linker_endpoints_are_disconnected")
        else:
            current = endpoint_names[1]
            path_atoms = [current]
            while current != endpoint_names[0]:
                current = parents[current]
                path_atoms.append(current)
            path_atoms.reverse()
            contour_length_A = sum(
                float(
                    np.linalg.norm(
                        np.asarray(linker_template[right], dtype=float)
                        - np.asarray(linker_template[left], dtype=float)
                    )
                )
                for left, right in zip(path_atoms, path_atoms[1:])
            )

    heavy_graph_cycle_rank = max(
        0,
        len(heavy_edges) - len(heavy_atoms) + (1 if heavy_atoms else 0),
    )
    heavy_atom_bonds_single_only = all(
        order == 1.0 for _atom_a, _atom_b, order in heavy_edges
    )
    flexible_acyclic_single_bond = bool(
        not reasons
        and heavy_graph_cycle_rank == 0
        and heavy_atom_bonds_single_only
        and path_bond_count is not None
        and path_bond_count >= 3
    )
    if flexible_acyclic_single_bond:
        linker_class = "flexible_acyclic_single_bond"
        initialization_strategy = "endpoint_anchored_affine_axial_stretch"
    elif heavy_graph_cycle_rank > 0 or not heavy_atom_bonds_single_only:
        linker_class = "constrained_cyclic_or_multiple_bond"
        initialization_strategy = "graph_distance_distributed_endpoint_displacement"
    else:
        linker_class = "short_or_branched_acyclic"
        initialization_strategy = "graph_distance_distributed_endpoint_displacement"

    return {
        "accepted": not reasons,
        "policy_version": CROSSLINKER_DEFERRED_REPAIR_INITIALIZATION_POLICY_VERSION,
        "reasons": reasons,
        "unknown_bond_atoms": unknown_bond_atoms,
        "linker_class": linker_class,
        "initialization_strategy": initialization_strategy,
        "atom_count": len(template_atoms),
        "heavy_atom_count": len(heavy_atoms),
        "heavy_atom_bond_count": len(heavy_edges),
        "heavy_graph_cycle_rank": heavy_graph_cycle_rank,
        "heavy_atom_bonds_single_only": heavy_atom_bonds_single_only,
        "endpoint_path_heavy_atom_bond_count": path_bond_count,
        "endpoint_path_atoms": path_atoms,
        "template_endpoint_path_contour_length_A": contour_length_A,
        "natural_fit_contour_skip_factor": 1.25,
        "structural_preconditions": {
            "finite_template_coordinates": True,
            "endpoints_present": True,
            "covalent_graph_connected": True,
            "bond_atom_references_valid": True,
        },
        "initial_geometry_acceptance_deferred_to_repair_state_machine": True,
    }


def _graph_distances(
    adjacency: dict[str, set[str]], start: str
) -> dict[str, int]:
    distances = {start: 0}
    queue = collections.deque([start])
    while queue:
        current = queue.popleft()
        for neighbor in sorted(adjacency[current]):
            if neighbor not in distances:
                distances[neighbor] = distances[current] + 1
                queue.append(neighbor)
    return distances


def _place_deferred_repair_crosslinker(
    template: dict[str, np.ndarray],
    bonds: list[tuple[str, str, float | str]],
    endpoint_names: tuple[str, str],
    target_a: np.ndarray,
    target_b: np.ndarray,
    *,
    classification: dict[str, Any],
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Create a deterministic endpoint-anchored state for downstream repair."""

    endpoint_a, endpoint_b = endpoint_names
    source_a = np.asarray(template[endpoint_a], dtype=float)
    source_b = np.asarray(template[endpoint_b], dtype=float)
    source_vector = source_b - source_a
    target_vector = np.asarray(target_b, dtype=float) - np.asarray(target_a, dtype=float)
    source_length = float(np.linalg.norm(source_vector))
    target_length = float(np.linalg.norm(target_vector))
    if source_length <= 1.0e-12 or target_length <= 1.0e-12:
        raise ValueError("Crosslinker source or target endpoints are degenerate")

    rotation = _rotation_from_vectors(source_vector, target_vector)
    fitted: dict[str, np.ndarray] = {}
    strategy = str(classification["initialization_strategy"])
    if strategy == "endpoint_anchored_affine_axial_stretch":
        source_unit = source_vector / source_length
        for name, coordinate in template.items():
            relative = np.asarray(coordinate, dtype=float) - source_a
            axial_length = float(np.dot(relative, source_unit))
            axial_fraction = axial_length / source_length
            perpendicular = relative - axial_length * source_unit
            fitted[name] = (
                np.asarray(target_a, dtype=float)
                + axial_fraction * target_vector
                + rotation @ perpendicular
            )
    else:
        adjacency: dict[str, set[str]] = {name: set() for name in template}
        for atom_a, atom_b, _order in bonds:
            adjacency[atom_a].add(atom_b)
            adjacency[atom_b].add(atom_a)
        distances_a = _graph_distances(adjacency, endpoint_a)
        distances_b = _graph_distances(adjacency, endpoint_b)
        rigid_endpoint_b = np.asarray(target_a, dtype=float) + rotation @ source_vector
        endpoint_residual = np.asarray(target_b, dtype=float) - rigid_endpoint_b
        for name, coordinate in template.items():
            denominator = distances_a[name] + distances_b[name]
            endpoint_b_weight = (
                float(distances_a[name]) / float(denominator)
                if denominator > 0
                else 0.0
            )
            rigid = (
                np.asarray(target_a, dtype=float)
                + rotation @ (np.asarray(coordinate, dtype=float) - source_a)
            )
            fitted[name] = rigid + endpoint_b_weight * endpoint_residual
    fitted[endpoint_a] = np.asarray(target_a, dtype=float).copy()
    fitted[endpoint_b] = np.asarray(target_b, dtype=float).copy()

    lengths_by_order: dict[str, list[float]] = collections.defaultdict(list)
    for atom_a, atom_b, order in bonds:
        lengths_by_order[str(_canonical_graph_bond_order(order))].append(
            float(np.linalg.norm(fitted[atom_b] - fitted[atom_a]))
        )
    maximum_internal_bond_A = max(
        (length for lengths in lengths_by_order.values() for length in lengths),
        default=0.0,
    )
    return fitted, {
        "method": f"{strategy}_deferred_to_repair_state_machine",
        "policy_version": CROSSLINKER_DEFERRED_REPAIR_INITIALIZATION_POLICY_VERSION,
        "classification": classification,
        "source_endpoint_distance_A": source_length,
        "target_endpoint_distance_A": target_length,
        "endpoint_distance_scale": target_length / source_length,
        "maximum_internal_bond_A": maximum_internal_bond_A,
        "maximum_internal_bond_by_order_A": {
            order: max(lengths) for order, lengths in sorted(lengths_by_order.items())
        },
        "bond_order_counts": {
            order: len(lengths) for order, lengths in sorted(lengths_by_order.items())
        },
        "pre_cleanup_internal_bond_hard_limit_A": None,
        "pre_cleanup_internal_bond_hard_limit_enforced": False,
        "bonded_cleanup_required": True,
        "acceptance_deferred_to_cleanup_hard_gates": True,
    }


def _compress_crosslinker_z_envelope(
    fitted: dict[str, np.ndarray],
    endpoint_names: tuple[str, str],
    *,
    box_z_A: float | None,
    z_margin_A: float = DRY2D_XLINK_PLACEMENT_MARGIN_A,
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Keep endpoints fixed while flattening only an overflowing z envelope."""

    if box_z_A is None:
        return fitted, {"applied": False, "reason": "periodic_or_unspecified_z"}
    lower = float(z_margin_A)
    upper = float(box_z_A) - float(z_margin_A)
    endpoint_a, endpoint_b = endpoint_names
    target_a = np.asarray(fitted[endpoint_a], dtype=float)
    target_b = np.asarray(fitted[endpoint_b], dtype=float)
    if not (lower <= target_a[2] <= upper and lower <= target_b[2] <= upper):
        return fitted, {
            "applied": False,
            "accepted": False,
            "reason": "endpoint_target_outside_z_safe_interval",
            "safe_interval_A": [lower, upper],
            "endpoint_z_A": [float(target_a[2]), float(target_b[2])],
        }

    axis = target_b - target_a
    axis_squared = float(np.dot(axis, axis))
    if axis_squared <= 1.0e-12:
        raise ValueError("Cannot compress z envelope with degenerate endpoints")
    scale = 1.0
    baselines: dict[str, float] = {}
    for name, coordinate in fitted.items():
        xyz = np.asarray(coordinate, dtype=float)
        fraction = min(
            1.0,
            max(0.0, float(np.dot(xyz - target_a, axis) / axis_squared)),
        )
        baseline_z = float(target_a[2] + fraction * axis[2])
        baselines[name] = baseline_z
        delta_z = float(xyz[2] - baseline_z)
        if delta_z > 0.0:
            scale = min(scale, max(0.0, (upper - baseline_z) / delta_z))
        elif delta_z < 0.0:
            scale = min(scale, max(0.0, (lower - baseline_z) / delta_z))

    compressed = {
        name: np.asarray(coordinate, dtype=float).copy()
        for name, coordinate in fitted.items()
    }
    for name, coordinate in compressed.items():
        if name in endpoint_names:
            continue
        baseline_z = baselines[name]
        coordinate[2] = baseline_z + scale * (float(coordinate[2]) - baseline_z)
    compressed[endpoint_a] = target_a.copy()
    compressed[endpoint_b] = target_b.copy()
    z_values = np.array([coordinate[2] for coordinate in compressed.values()])
    accepted = bool(np.all(z_values >= lower - 1.0e-9) and np.all(z_values <= upper + 1.0e-9))
    return compressed, {
        "applied": scale < 1.0 - 1.0e-12,
        "accepted": accepted,
        "method": "endpoint_fixed_global_perpendicular_z_envelope_scaling",
        "z_perpendicular_scale": scale,
        "safe_interval_A": [lower, upper],
        "z_min_A": float(z_values.min()),
        "z_max_A": float(z_values.max()),
        "acceptance_deferred_to_cleanup_hard_gates": True,
    }


def _fit_crosslinker_with_target_fallback(
    *,
    target_candidates: list[dict[str, Any]],
    linker_template: dict[str, np.ndarray],
    linker_bonds: list[tuple[str, str, float | str]],
    linker_elements: dict[str, str],
    linker_formal_charges: dict[str, int],
    endpoint_names: tuple[str, str],
    existing_points_A: np.ndarray,
    box_z_A: float | None,
    internal_bond_hard_limit_A: float | None = 4.0,
    allow_deferred_repair_initialization: bool = False,
) -> tuple[dict[str, np.ndarray], dict[str, Any], dict[str, Any], float]:
    """Fit the preferred endpoint targets, then try alternatives if wall-infeasible."""

    if not target_candidates:
        raise ValueError("No crosslinker endpoint target candidates were generated")

    attempts: list[dict[str, Any]] = []
    initialization_classification = (
        _classify_crosslinker_initialization(
            linker_template,
            linker_bonds,
            linker_elements,
            endpoint_names,
        )
        if allow_deferred_repair_initialization
        else None
    )
    if (
        initialization_classification is not None
        and not initialization_classification["accepted"]
    ):
        raise ValueError(
            "Crosslinker chemical graph is invalid for deterministic placement: "
            + ",".join(initialization_classification["reasons"])
        )
    best_fallback: tuple[tuple[Any, ...], dict[str, Any]] | None = None
    selected: dict[str, Any] | None = None
    for rank, candidate in enumerate(target_candidates):
        target_a = np.asarray(candidate["target_a"], dtype=float)
        target_b = np.asarray(candidate["target_b"], dtype=float)
        target_length = float(np.linalg.norm(target_b - target_a))
        target_audit = {
            **candidate["audit"],
            "candidate_rank": rank,
            "candidate_count": len(target_candidates),
        }
        if target_length <= 1.0e-12:
            attempts.append(
                {
                    "candidate_rank": rank,
                    "candidate_order": int(candidate["candidate_order"]),
                    "fit_succeeded": False,
                    "failure": "degenerate_target_endpoints",
                    "endpoint_target_selection": target_audit,
                }
            )
            continue
        contour_length_A = (
            initialization_classification.get(
                "template_endpoint_path_contour_length_A"
            )
            if initialization_classification
            and initialization_classification.get("accepted")
            else None
        )
        if (
            contour_length_A is not None
            and target_length > 1.25 * float(contour_length_A)
        ):
            attempts.append(
                {
                    "candidate_rank": rank,
                    "candidate_order": int(candidate["candidate_order"]),
                    "fit_succeeded": False,
                    "failure": "target_exceeds_flexible_linker_contour_bound",
                    "target_endpoint_distance_A": target_length,
                    "natural_fit_contour_bound_A": 1.25
                    * float(contour_length_A),
                    "endpoint_target_selection": target_audit,
                }
            )
            continue
        try:
            fitted, fit_audit = _relax_crosslinker_to_endpoints(
                linker_template,
                linker_bonds,
                linker_elements,
                linker_formal_charges,
                endpoint_names,
                target_a,
                target_b,
                internal_bond_hard_limit_A=internal_bond_hard_limit_A,
            )
            fitted, orientation = _orient_crosslinker_about_endpoint_axis(
                fitted,
                endpoint_names,
                box_z_A=box_z_A,
                existing_points_A=existing_points_A,
            )
        except (RuntimeError, ValueError) as exc:
            attempts.append(
                {
                    "candidate_rank": rank,
                    "candidate_order": int(candidate["candidate_order"]),
                    "fit_succeeded": False,
                    "failure": f"{type(exc).__name__}: {exc}",
                    "endpoint_target_selection": target_audit,
                }
            )
            continue

        fit_audit["endpoint_axis_orientation"] = orientation
        fit_audit["endpoint_target_selection"] = target_audit
        attempt = {
            "candidate_rank": rank,
            "candidate_order": int(candidate["candidate_order"]),
            "fit_succeeded": True,
            "z_bounds_satisfied": bool(orientation["z_bounds_satisfied"]),
            "z_out_of_bounds_atom_count": int(
                orientation["z_out_of_bounds_atom_count"]
            ),
            "maximum_z_overflow_A": float(orientation["maximum_z_overflow_A"]),
            "severe_overlap_count_below_0_8_A": int(
                orientation["severe_overlap_count_below_0_8_A"]
            ),
            "minimum_nonendpoint_clearance_A": orientation[
                "minimum_nonendpoint_clearance_A"
            ],
            "endpoint_target_selection": target_audit,
        }
        attempts.append(attempt)
        minimum_clearance = orientation["minimum_nonendpoint_clearance_A"]
        fallback_score = (
            0 if orientation["z_bounds_satisfied"] else 1,
            int(orientation["z_out_of_bounds_atom_count"]),
            round(float(orientation["maximum_z_overflow_A"]), 12),
            int(orientation["severe_overlap_count_below_0_8_A"]),
            -float(minimum_clearance)
            if minimum_clearance is not None
            else math.inf,
            tuple(candidate["score"]),
        )
        result = {
            "fitted": fitted,
            "fit_audit": fit_audit,
            "target_audit": target_audit,
            "clearance": float(candidate["clearance"]),
            "candidate_rank": rank,
            "candidate_order": int(candidate["candidate_order"]),
        }
        if best_fallback is None or fallback_score < best_fallback[0]:
            best_fallback = (fallback_score, result)
        if orientation["z_bounds_satisfied"]:
            selected = result
            break

    if (
        selected is None
        and best_fallback is not None
        and not allow_deferred_repair_initialization
    ):
        selected = best_fallback[1]
    deferred_attempts: list[dict[str, Any]] = []
    if selected is None and allow_deferred_repair_initialization:
        assert initialization_classification is not None
        if initialization_classification["accepted"]:
            deferred_best: tuple[tuple[Any, ...], dict[str, Any]] | None = None
            for rank, candidate in enumerate(target_candidates):
                target_a = np.asarray(candidate["target_a"], dtype=float)
                target_b = np.asarray(candidate["target_b"], dtype=float)
                target_audit = {
                    **candidate["audit"],
                    "candidate_rank": rank,
                    "candidate_count": len(target_candidates),
                }
                try:
                    fitted, fit_audit = _place_deferred_repair_crosslinker(
                        linker_template,
                        linker_bonds,
                        endpoint_names,
                        target_a,
                        target_b,
                        classification=initialization_classification,
                    )
                    fitted, orientation = _orient_crosslinker_about_endpoint_axis(
                        fitted,
                        endpoint_names,
                        box_z_A=box_z_A,
                        existing_points_A=existing_points_A,
                    )
                    z_envelope_repair: dict[str, Any] = {
                        "applied": False,
                        "reason": "axis_orientation_already_z_safe",
                    }
                    if not orientation["z_bounds_satisfied"]:
                        fitted, z_envelope_repair = _compress_crosslinker_z_envelope(
                            fitted,
                            endpoint_names,
                            box_z_A=box_z_A,
                        )
                        if z_envelope_repair.get("accepted"):
                            z_values = np.array(
                                [coordinate[2] for coordinate in fitted.values()]
                            )
                            orientation = {
                                **orientation,
                                "z_out_of_bounds_atom_count": 0,
                                "maximum_z_overflow_A": 0.0,
                                "z_min_A": float(z_values.min()),
                                "z_max_A": float(z_values.max()),
                                "z_bounds_satisfied": True,
                                "post_orientation_z_envelope_repair": True,
                            }
                except (RuntimeError, ValueError) as exc:
                    deferred_attempts.append(
                        {
                            "candidate_rank": rank,
                            "candidate_order": int(candidate["candidate_order"]),
                            "fit_succeeded": False,
                            "failure": f"{type(exc).__name__}: {exc}",
                        }
                    )
                    continue
                fit_audit["endpoint_axis_orientation"] = orientation
                fit_audit["z_envelope_repair"] = z_envelope_repair
                fit_audit["endpoint_target_selection"] = target_audit
                deferred_attempts.append(
                    {
                        "candidate_rank": rank,
                        "candidate_order": int(candidate["candidate_order"]),
                        "fit_succeeded": True,
                        "z_bounds_satisfied": bool(orientation["z_bounds_satisfied"]),
                        "z_out_of_bounds_atom_count": int(
                            orientation["z_out_of_bounds_atom_count"]
                        ),
                        "initialization_strategy": initialization_classification[
                            "initialization_strategy"
                        ],
                        "z_envelope_repair": z_envelope_repair,
                    }
                )
                minimum_clearance = orientation["minimum_nonendpoint_clearance_A"]
                deferred_score = (
                    0 if orientation["z_bounds_satisfied"] else 1,
                    int(orientation["z_out_of_bounds_atom_count"]),
                    round(float(orientation["maximum_z_overflow_A"]), 12),
                    int(orientation["severe_overlap_count_below_0_8_A"]),
                    -float(minimum_clearance)
                    if minimum_clearance is not None
                    else math.inf,
                    tuple(candidate["score"]),
                )
                result = {
                    "fitted": fitted,
                    "fit_audit": fit_audit,
                    "target_audit": target_audit,
                    "clearance": float(candidate["clearance"]),
                    "candidate_rank": rank,
                    "candidate_order": int(candidate["candidate_order"]),
                }
                if deferred_best is None or deferred_score < deferred_best[0]:
                    deferred_best = (deferred_score, result)
                if orientation["z_bounds_satisfied"]:
                    selected = result
                    break
            if selected is None and deferred_best is not None:
                selected = deferred_best[1]
    if selected is None and best_fallback is not None:
        selected = best_fallback[1]
    if selected is None:
        failures = [row.get("failure", "unknown") for row in attempts]
        classification_text = (
            f"; initialization_classification={initialization_classification}"
            if initialization_classification is not None
            else ""
        )
        raise ValueError(
            "No crosslinker endpoint target candidate could be fitted: "
            + "; ".join(failures)
            + classification_text
        )

    selected["fit_audit"]["full_envelope_target_fallback"] = {
        "policy_version": CROSSLINKER_TARGET_FALLBACK_POLICY_VERSION,
        "candidate_count": len(target_candidates),
        "attempts_evaluated": len(attempts),
        "selected_candidate_rank": int(selected["candidate_rank"]),
        "selected_candidate_order": int(selected["candidate_order"]),
        "fallback_used": bool(selected["candidate_rank"] > 0),
        "selected_z_bounds_satisfied": bool(
            selected["fit_audit"]["endpoint_axis_orientation"][
                "z_bounds_satisfied"
            ]
        ),
        "attempts": attempts,
        "deferred_repair_initialization_allowed": (
            allow_deferred_repair_initialization
        ),
        "deferred_repair_initialization_used": bool(
            selected["fit_audit"].get("policy_version")
            == CROSSLINKER_DEFERRED_REPAIR_INITIALIZATION_POLICY_VERSION
        ),
        "initialization_classification": initialization_classification,
        "deferred_repair_initialization_attempts": deferred_attempts,
    }
    return (
        selected["fitted"],
        selected["fit_audit"],
        selected["target_audit"],
        selected["clearance"],
    )


def _dedup_projected_rows(rows: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    grouped: dict[str, dict[str, dict[str, str]]] = collections.defaultdict(dict)
    for row in rows:
        state = row["target_state"]
        name = row["rtp_atom_name"]
        existing = grouped[state].get(name)
        if existing is None:
            grouped[state][name] = row
            continue
        if (
            existing["element"] != row["element"]
            or existing["atom_type"] != row["atom_type"]
        ):
            raise ValueError(f"Inconsistent duplicate projection for {state}:{name}")
    return {state: list(by_name.values()) for state, by_name in grouped.items()}


def _rtp_canonical_projected_rows(package_dir: Path) -> list[dict[str, str]]:
    """Use the final academic-OPLS RTP names when contexts renamed atoms.

    CU-state typing graphs predate the overlapping-fragment parameterization
    step.  The latter deliberately gives chemically corresponding NORMAL and
    BRANCH atoms one stable RTP name so cross-residue references and specbond
    rules remain valid.  Structure builders must consume that same namespace.
    """

    package_dir = package_dir.resolve()
    rows = _read_csv(package_dir / "cu_state_projected_atom_types.csv")
    normalized_path = package_dir / "normalized_chemical_input.json"
    normalized = read_json(normalized_path) if normalized_path.is_file() else {}
    backend = str(normalized.get("force_field_backend", ""))
    projection_paths: list[Path]
    if backend in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        projection_paths = [
            package_dir
            / backend_root_name(backend)
            / "crosslinked_atom_projection.csv"
        ]
    else:
        projection_paths = [
            package_dir / "ligpargen_full/crosslinked_atom_projection.csv",
            package_dir / "boss_direct_full/crosslinked_atom_projection.csv",
        ]
    available = [path for path in projection_paths if path.is_file()]
    if not available:
        return rows
    if len(available) != 1:
        raise ValueError(
            "Multiple academic-OPLS crosslinked atom projections are present: "
            + ", ".join(str(path) for path in available)
        )

    canonical_names: dict[tuple[str, str], str] = {}
    for row in _read_csv(available[0]):
        state = str(row.get("state", row.get("target_state", "")))
        context_name = str(
            row.get("context_local_atom_name", row.get("rtp_atom_name", ""))
        )
        canonical_name = str(row.get("rtp_atom_name", ""))
        if not state or not context_name or not canonical_name:
            raise ValueError(
                f"Incomplete canonical atom-name projection row in {available[0]}"
            )
        key = (state, context_name)
        prior = canonical_names.setdefault(key, canonical_name)
        if prior != canonical_name:
            raise ValueError(
                "Conflicting canonical atom names for "
                f"{state}:{context_name}: {prior} != {canonical_name}"
            )

    result: list[dict[str, str]] = []
    for row in rows:
        updated = dict(row)
        key = (str(row["target_state"]), str(row["rtp_atom_name"]))
        updated["rtp_atom_name"] = canonical_names.get(key, key[1])
        result.append(updated)
    return result


def _unwrapped_graph_coordinates_nm(graph: dict[str, Any], *, aggressive_edge_fold: bool = True) -> dict[str, np.ndarray]:
    raw = {
        node["mol2_name"]: np.array([float(node["x"]), float(node["y"]), float(node["z"])], dtype=float)
        for node in graph["nodes"]
    }
    node_by_name = {node["mol2_name"]: node for node in graph["nodes"]}
    by_residue: dict[str, list[np.ndarray]] = collections.defaultdict(list)
    for node in graph["nodes"]:
        by_residue[node["residue_instance_id"]].append(raw[node["mol2_name"]])
    periods: dict[str, np.ndarray] = {}
    for residue, coords in by_residue.items():
        arr = np.array(coords)
        span = arr.max(axis=0) - arr.min(axis=0)
        periods[residue] = np.where(span > 0.3, span + 0.15, 0.0)

    adjacency: dict[str, list[tuple[float, str]]] = collections.defaultdict(list)
    for edge in graph.get("edges", []):
        a = edge["a"]
        b = edge["b"]
        node_a = node_by_name.get(a)
        node_b = node_by_name.get(b)
        if node_a is None or node_b is None:
            continue
        if node_a["residue_instance_id"] != node_b["residue_instance_id"]:
            continue
        edge_length = float(np.linalg.norm(raw[b] - raw[a]))
        adjacency[a].append((edge_length, b))
        adjacency[b].append((edge_length, a))
    for neighbors in adjacency.values():
        neighbors.sort(key=lambda item: (item[0], item[1]))

    unwrapped: dict[str, np.ndarray] = {}
    for start in raw:
        if start in unwrapped:
            continue
        unwrapped[start] = raw[start].copy()
        queue = collections.deque([start])
        while queue:
            current = queue.popleft()
            current_node = node_by_name[current]
            period = periods[current_node["residue_instance_id"]]
            for _edge_length, neighbor in adjacency.get(current, []):
                if neighbor in unwrapped:
                    continue
                delta = raw[neighbor] - raw[current]
                for axis in range(3):
                    if period[axis] > 0.0:
                        delta[axis] -= round(float(delta[axis] / period[axis])) * period[axis]
                    if aggressive_edge_fold and abs(float(delta[axis])) > 0.3:
                        delta[axis] = -math.copysign(0.15, float(delta[axis]))
                unwrapped[neighbor] = unwrapped[current] + delta
                queue.append(neighbor)
    return unwrapped


def _load_template_coordinates(package_dir: Path, grouped: dict[str, list[dict[str, str]]]) -> dict[str, dict[str, np.ndarray]]:
    graph_cache: dict[str, dict[str, Any]] = {}
    coord_cache: dict[str, dict[str, np.ndarray]] = {}
    templates: dict[str, dict[str, np.ndarray]] = {}
    for state, rows in grouped.items():
        coords: dict[str, np.ndarray] = {}
        for row in rows:
            model = row["source_model"]
            if model not in graph_cache:
                graph_cache[model] = read_json(
                    package_dir / "cru_neighborhood_typing" / f"{model}_graph.json"
                )
                coord_cache[model] = _unwrapped_graph_coordinates_nm(graph_cache[model])
            node_by_name = {
                node["mol2_name"]: node
                for node in graph_cache[model]["nodes"]
            }
            node = node_by_name[row["source_atom"]]
            # The graph stores coordinates in nm, while the PDB builders in
            # this module place atoms in Angstrom.
            coords[row["rtp_atom_name"]] = 10.0 * coord_cache[model][node["mol2_name"]]
        center = np.mean(np.array(list(coords.values())), axis=0)
        templates[state] = {name: xyz - center for name, xyz in coords.items()}
    return templates


def _load_resp_crosslinker_template(
    package_dir: Path,
    required_atom_names: set[str],
) -> tuple[
    dict[str, np.ndarray],
    list[tuple[str, str, float | str]],
    dict[str, int],
    dict[str, Any],
]:
    """Load a bond-length-valid XLINK conformation from a branch RESP model."""

    diagnostics: list[dict[str, Any]] = []
    for graph_path in sorted(
        (package_dir / "cu_state_resp_models").glob(
            "branch_state_*_resp_graph.json"
        )
    ):
        graph = read_json(graph_path)
        by_name: dict[str, np.ndarray] = {}
        formal_charge_by_name: dict[str, int] = {}
        local_name_by_mol2: dict[str, str] = {}
        duplicates: list[str] = []
        for node in graph.get("nodes", []):
            if (
                node.get("component_id") != "crosslinker"
                or node.get("project_role") != "retained"
            ):
                continue
            atom_name = str(node.get("local_atom_name") or "")
            if not atom_name:
                continue
            if atom_name in by_name:
                duplicates.append(atom_name)
                continue
            by_name[atom_name] = np.array(
                [float(node[axis]) for axis in ("x", "y", "z")],
                dtype=float,
            )
            formal_charge_by_name[atom_name] = int(node.get("formal_charge", 0))
            local_name_by_mol2[str(node["mol2_name"])] = atom_name
        missing = sorted(required_atom_names - set(by_name))
        diagnostics.append(
            {
                "graph": str(graph_path),
                "atom_count": len(by_name),
                "missing_atom_names": missing,
                "duplicate_atom_names": sorted(set(duplicates)),
            }
        )
        if missing or duplicates:
            continue
        bonds = []
        for edge in graph.get("edges", []):
            atom_a = local_name_by_mol2.get(str(edge.get("a")))
            atom_b = local_name_by_mol2.get(str(edge.get("b")))
            if atom_a is not None and atom_b is not None:
                bonds.append((atom_a, atom_b, _canonical_graph_bond_order(edge["order"])))
        bond_order_counts = collections.Counter(str(order) for _, _, order in bonds)
        center = np.mean(np.array(list(by_name.values())), axis=0)
        return (
            {name: xyz - center for name, xyz in by_name.items()},
            bonds,
            formal_charge_by_name,
            {
                "source": str(graph_path),
                "source_kind": "branch_resp_model_graph",
                "coordinate_unit": "angstrom",
                "atom_count": len(by_name),
                "bond_count": len(bonds),
                "bond_order_counts": dict(sorted(bond_order_counts.items())),
                "nonzero_formal_charge_atom_count": sum(
                    charge != 0 for charge in formal_charge_by_name.values()
                ),
                "diagnostics": diagnostics,
            },
        )
    raise ValueError(
        "No branch RESP model contains a complete, unambiguous XLINK geometry; "
        f"diagnostics={diagnostics}"
    )


def _canonical_graph_bond_order(order: Any) -> float | str:
    text = str(order).strip().lower()
    if text in {"ar", "aromatic"}:
        return "ar"
    numeric = float(order)
    if abs(numeric - 1.5) < 1.0e-6:
        return "ar"
    for supported in (1.0, 2.0, 3.0):
        if abs(numeric - supported) < 1.0e-6:
            return supported
    raise ValueError(f"Unsupported crosslinker graph bond order {order!r}")


def _rdkit_bond_type(order: float | str) -> Chem.BondType:
    canonical = _canonical_graph_bond_order(order)
    if canonical == "ar":
        return Chem.BondType.AROMATIC
    return {
        1.0: Chem.BondType.SINGLE,
        2.0: Chem.BondType.DOUBLE,
        3.0: Chem.BondType.TRIPLE,
    }[canonical]


def _aromatic_ring_planarity_a(
    mol: Chem.Mol,
    fitted: dict[str, np.ndarray],
    names: list[str],
) -> tuple[int, float]:
    ring_count = 0
    maximum = 0.0
    for ring in Chem.GetSymmSSSR(mol):
        indices = [int(index) for index in ring]
        if len(indices) < 3 or not all(
            mol.GetAtomWithIdx(index).GetIsAromatic() for index in indices
        ):
            continue
        points = np.array([fitted[names[index]] for index in indices], dtype=float)
        centered = points - points.mean(axis=0)
        _u, _s, vh = np.linalg.svd(centered, full_matrices=False)
        maximum = max(maximum, float(np.abs(centered @ vh[-1]).max()))
        ring_count += 1
    return ring_count, maximum


def _relax_crosslinker_to_endpoints(
    template: dict[str, np.ndarray],
    bonds: list[tuple[str, str, float | str]],
    elements: dict[str, str],
    formal_charges: dict[str, int],
    endpoint_names: tuple[str, str],
    target_a: np.ndarray,
    target_b: np.ndarray,
    *,
    internal_bond_hard_limit_A: float | None = 4.0,
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Unfold a flexible linker while keeping its endpoint atoms fixed."""

    names = list(template)
    index_by_name = {name: index for index, name in enumerate(names)}
    aromatic_atoms = {
        atom_name
        for atom_a, atom_b, order in bonds
        if _canonical_graph_bond_order(order) == "ar"
        for atom_name in (atom_a, atom_b)
    }
    rw_mol = Chem.RWMol()
    for name in names:
        atom = Chem.Atom(elements[name])
        atom.SetFormalCharge(int(formal_charges.get(name, 0)))
        atom.SetIsAromatic(name in aromatic_atoms)
        atom.SetNoImplicit(True)
        rw_mol.AddAtom(atom)
    for atom_a, atom_b, order in bonds:
        rw_mol.AddBond(
            index_by_name[atom_a],
            index_by_name[atom_b],
            _rdkit_bond_type(order),
        )
    mol = rw_mol.GetMol()
    Chem.SanitizeMol(mol)

    endpoint_a, endpoint_b = endpoint_names
    source_vector = template[endpoint_b] - template[endpoint_a]
    target_vector = target_b - target_a
    if float(np.dot(source_vector, source_vector)) <= 1.0e-12:
        raise ValueError("Crosslinker source endpoints are degenerate")
    target_length = float(np.linalg.norm(target_vector))
    if target_length <= 1.0e-12:
        raise ValueError("Crosslinker target endpoints are degenerate")
    if not AllChem.UFFHasAllMoleculeParams(mol):
        raise ValueError("UFF lacks parameters for the crosslinker endpoint relaxation model")

    endpoint_a_index = index_by_name[endpoint_a]
    endpoint_b_index = index_by_name[endpoint_b]
    best: tuple[float, dict[str, np.ndarray], int, int] | None = None
    for attempt in range(12):
        trial = Chem.Mol(mol)
        bounds = rdDistGeom.GetMoleculeBoundsMatrix(trial)
        low_index = min(endpoint_a_index, endpoint_b_index)
        high_index = max(endpoint_a_index, endpoint_b_index)
        bounds[low_index, high_index] = target_length + 0.02
        bounds[high_index, low_index] = max(0.01, target_length - 0.02)
        params = AllChem.ETKDGv3()
        params.randomSeed = 0x5EED + attempt
        params.useRandomCoords = True
        params.SetBoundsMat(bounds)
        if AllChem.EmbedMolecule(trial, params) != 0:
            continue
        conformer = trial.GetConformer()
        embedded_a = np.array(conformer.GetAtomPosition(endpoint_a_index), dtype=float)
        embedded_b = np.array(conformer.GetAtomPosition(endpoint_b_index), dtype=float)
        rotation = _rotation_from_vectors(embedded_b - embedded_a, target_vector)
        for index in range(trial.GetNumAtoms()):
            xyz = np.array(conformer.GetAtomPosition(index), dtype=float)
            placed = target_a + rotation @ (xyz - embedded_a)
            conformer.SetAtomPosition(index, Point3D(*map(float, placed)))
        conformer.SetAtomPosition(endpoint_a_index, Point3D(*map(float, target_a)))
        conformer.SetAtomPosition(endpoint_b_index, Point3D(*map(float, target_b)))
        force_field = AllChem.UFFGetMoleculeForceField(
            trial,
            confId=0,
            ignoreInterfragInteractions=True,
        )
        force_field.AddFixedPoint(endpoint_a_index)
        force_field.AddFixedPoint(endpoint_b_index)
        force_field.Initialize()
        convergence_code = int(force_field.Minimize(maxIts=4000))
        fitted = {
            name: np.array(conformer.GetAtomPosition(index), dtype=float)
            for name, index in index_by_name.items()
        }
        max_bond_length = max(
            (
                float(np.linalg.norm(fitted[atom_b] - fitted[atom_a]))
                for atom_a, atom_b, _order in bonds
            ),
            default=0.0,
        )
        if best is None or max_bond_length < best[0]:
            best = (max_bond_length, fitted, convergence_code, attempt)
        if max_bond_length <= 2.0:
            break
    if best is None:
        raise ValueError(
            "RDKit distance geometry could not embed the crosslinker at endpoint "
            f"distance {target_length:.3f} A"
        )
    max_bond_length, fitted, convergence_code, attempt = best
    if not math.isfinite(max_bond_length) or (
        internal_bond_hard_limit_A is not None
        and max_bond_length > internal_bond_hard_limit_A
    ):
        limit_text = (
            f"{internal_bond_hard_limit_A:.3f} A"
            if internal_bond_hard_limit_A is not None
            else "disabled"
        )
        raise ValueError(
            "Endpoint-constrained crosslinker relaxation produced an internal "
            "bond outside the repairable pre-cleanup range "
            f"({max_bond_length:.3f} A; hard limit {limit_text})"
        )
    lengths_by_order: dict[str, list[float]] = collections.defaultdict(list)
    for atom_a, atom_b, order in bonds:
        lengths_by_order[str(_canonical_graph_bond_order(order))].append(
            float(np.linalg.norm(fitted[atom_b] - fitted[atom_a]))
        )
    aromatic_ring_count, aromatic_planarity_max = _aromatic_ring_planarity_a(
        mol, fitted, names
    )
    if aromatic_planarity_max > 0.25:
        raise ValueError(
            "Endpoint-constrained crosslinker relaxation distorted an aromatic "
            f"ring out of plane ({aromatic_planarity_max:.3f} A)"
        )
    return fitted, {
        "method": "rdkit_etkdg_then_uff_fixed_endpoints",
        "chemical_graph_policy": "preserve_resp_graph_bond_orders_and_formal_charges",
        "embedding_attempt": attempt,
        "convergence_code": convergence_code,
        "target_endpoint_distance_A": target_length,
        "maximum_internal_bond_A": max_bond_length,
        "pre_cleanup_internal_bond_warning_A": 2.0,
        "pre_cleanup_internal_bond_hard_limit_A": internal_bond_hard_limit_A,
        "pre_cleanup_internal_bond_hard_limit_enforced": (
            internal_bond_hard_limit_A is not None
        ),
        "bonded_cleanup_required": max_bond_length > 2.0,
        "maximum_internal_bond_by_order_A": {
            order: max(lengths) for order, lengths in sorted(lengths_by_order.items())
        },
        "bond_order_counts": {
            order: len(lengths) for order, lengths in sorted(lengths_by_order.items())
        },
        "aromatic_ring_count": aromatic_ring_count,
        "maximum_aromatic_ring_out_of_plane_A": aromatic_planarity_max,
    }


def _pdb_atom_line(
    serial: int,
    atom_name: str,
    residue_name: str,
    chain_id: str,
    residue_number: int,
    xyz: np.ndarray,
    element: str,
) -> str:
    x, y, z = xyz
    return (
        f"ATOM  {serial:5d} {atom_name:>4s} {residue_name:>3s} "
        f"{chain_id:1s}{residue_number:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}"
    )


def build_all_atom_membrane(
    package_dir: Path,
    *,
    chains: int = 10,
    cus_per_chain: int = 150,
    crosslinks: int = 120,
    candidate_index: int = 0,
    geometry_mode: str = "dry_2d_membrane",
    selector_distance_policy: str = "window",
    selector_distance_window_A: tuple[float, float] = DEFAULT_SELECTOR_DISTANCE_WINDOW_A,
    selector_plan: dict[str, Any] | None = None,
    experimental_crosslinker_internal_bond_hard_limit_A: float | None = 4.0,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    normalized = read_json(package_dir / "normalized_chemical_input.json")
    ordered_cu_count = len(normalized["ordered_CU"])
    system_name = "system"
    chemical_audit = package_dir / "chemical_input_audit.json"
    if chemical_audit.exists():
        system_name = str(read_json(chemical_audit).get("name") or system_name)
    plan = selector_plan
    selector_reused = plan is not None
    if plan is None:
        plan = resolve_membrane_plan(
            package_dir,
            chains=chains,
            cus_per_chain=cus_per_chain,
            crosslinks=crosslinks,
            candidate_index=candidate_index,
            geometry_mode=geometry_mode,
            selector_distance_policy=selector_distance_policy,
            selector_distance_window_A=selector_distance_window_A,
        )
    provenance_validation = validate_membrane_plan(
        package_dir,
        plan,
        chains=chains,
        cus_per_chain=cus_per_chain,
        crosslinks=crosslinks,
        candidate_index=candidate_index,
        geometry_mode=geometry_mode,
        selector_distance_policy=selector_distance_policy,
        selector_distance_window_A=selector_distance_window_A,
    )
    if not provenance_validation["accepted"]:
        raise ValueError(
            "Cannot build all-atom membrane from a stale selector plan: "
            + ", ".join(provenance_validation["failures"])
        )
    if not plan["accepted_as_selector_plan"]:
        raise ValueError("Cannot build all-atom membrane from a rejected selector plan")

    grouped = _dedup_projected_rows(_rtp_canonical_projected_rows(package_dir))
    templates = _load_template_coordinates(package_dir, grouped)
    linker_required_names = {
        str(row["rtp_atom_name"]) for row in grouped.get("XLINK", [])
    }
    if not linker_required_names:
        raise ValueError("Projected atom table does not contain an XLINK state")
    (
        linker_template,
        linker_bonds,
        linker_formal_charges,
        linker_template_audit,
    ) = _load_resp_crosslinker_template(package_dir, linker_required_names)
    templates["XLINK"] = linker_template
    linker_elements = {
        str(row["rtp_atom_name"]): str(row["element"])
        for row in grouped["XLINK"]
    }
    branch_atom_by_residue = _branch_atom_by_residue(package_dir)
    endpoint_contract = _crosslinker_endpoint_contract(package_dir)
    linker_atoms = (
        str(endpoint_contract["A"]["linker_atom"]),
        str(endpoint_contract["B"]["linker_atom"]),
    )
    target_distance_a_A = float(endpoint_contract["A"]["target_distance_A"])
    target_distance_b_A = float(endpoint_contract["B"]["target_distance_A"])
    relaxed_source = _first_dry_relaxed_source(package_dir)
    relaxed_atoms_by_residue: dict[int, dict[str, Any]] = {}
    relaxed_inventory_by_key: dict[tuple[int, int], dict[str, str]] = {}
    relaxed_box: np.ndarray | None = None
    relaxed_polymer_coordinate_source = "raw_proxy_no_first_dry_relaxed_source"
    if relaxed_source is not None:
        (
            relaxed_atoms_by_residue,
            relaxed_box,
            relaxed_inventory,
            relaxed_coordinate_source,
        ) = relaxed_source
        relaxed_inventory_by_key = {
            (int(row["chain_index"]), int(row["cu_index_in_chain"])): row
            for row in relaxed_inventory
        }
        relaxed_polymer_coordinate_source = str(relaxed_coordinate_source)

    links = _read_csv(package_dir / "crosslink_selection_report.csv")
    endpoint_rows = _read_csv(package_dir / "membrane_endpoint_plan.csv")
    selected: dict[tuple[int, int], dict[str, str]] = {}
    for row in endpoint_rows:
        selected[(int(row["chain_index"]), int(row["cu_index_in_chain"]))] = row

    chain_ids = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
    if chains + 1 > len(chain_ids):
        raise ValueError("PDB output supports at most 61 polymer chains plus one linker chain")

    atoms: list[dict[str, Any]] = []
    residue_inventory: list[dict[str, Any]] = []
    branch_xyz: dict[tuple[int, int], np.ndarray] = {}
    branch_serial: dict[tuple[int, int], int] = {}
    serial = 1
    residue_number = 1
    cu_count_per_cru = ordered_cu_count

    for chain in range(chains):
        chain_id = chain_ids[chain]
        for cu_index in range(cus_per_chain):
            cu_in_cru = cu_index % cu_count_per_cru
            if cu_index == 0:
                state = "CU0_START"
            elif cu_index == cus_per_chain - 1:
                state = f"CU{cu_count_per_cru - 1}_END"
            elif (chain, cu_index) in selected:
                state = f"CU{cu_in_cru}_BRANCH"
            else:
                state = f"CU{cu_in_cru}_NORMAL"
            residue = state_to_gromacs_residue(state)
            proxy = _raw_proxy_xyz(
                {
                    "chain_index": chain,
                    "cu_index_in_chain": cu_index,
                }
            )
            base = np.array(
                [
                    proxy[0],
                    proxy[1],
                    proxy[2],
                ],
                dtype=float,
            )
            relaxed_residue = None
            relaxed_inventory_row = relaxed_inventory_by_key.get((chain, cu_index))
            if relaxed_inventory_row is not None:
                relaxed_residue = relaxed_atoms_by_residue.get(
                    int(relaxed_inventory_row["residue_number"])
                )
            atom_start = serial
            for row in grouped[state]:
                atom_name = row["rtp_atom_name"]
                if (
                    relaxed_residue is not None
                    and atom_name in relaxed_residue.get("atoms", {})
                ):
                    xyz = relaxed_residue["atoms"][atom_name].copy()
                else:
                    xyz = templates[state][atom_name] + base
                atoms.append(
                    {
                        "serial": serial,
                        "atom_name": atom_name,
                        "residue_name": residue,
                        "chain_id": chain_id,
                        "residue_number": residue_number,
                        "xyz": xyz,
                        "element": row["element"],
                    }
                )
                if state.endswith("_BRANCH") and atom_name == branch_atom_by_residue[residue]:
                    branch_xyz[(chain, cu_index)] = xyz
                    branch_serial[(chain, cu_index)] = serial
                serial += 1
            residue_inventory.append(
                {
                    "residue_number": residue_number,
                    "chain_index": chain,
                    "chain_id": chain_id,
                    "cu_index_in_chain": cu_index,
                    "cu_index_in_cru": cu_in_cru,
                    "target_state": state,
                    "residue_name": residue,
                    "atom_start": atom_start,
                    "atom_end": serial - 1,
                    "atom_count": serial - atom_start,
                }
            )
            residue_number += 1

    linker_template = templates["XLINK"]
    source_a = linker_template[linker_atoms[0]]
    source_b = linker_template[linker_atoms[1]]
    source_vector = source_b - source_a
    source_vector_norm_sq = float(np.dot(source_vector, source_vector))
    if source_vector_norm_sq <= 1.0e-12:
        raise ValueError("XLINK template endpoints are degenerate")
    source_length = math.sqrt(source_vector_norm_sq)
    insertion_rows: list[dict[str, Any]] = []
    linker_inventory: list[dict[str, Any]] = []
    linker_fit_audits: list[dict[str, Any]] = []
    linker_chain = chain_ids[chains]
    selected_branch_points = {
        key: value.copy() for key, value in branch_xyz.items()
    }

    def endpoint_unit_candidates(base_unit: np.ndarray) -> list[np.ndarray]:
        base_unit = base_unit / np.linalg.norm(base_unit)
        trial = np.array([0.0, 0.0, 1.0])
        if abs(float(np.dot(base_unit, trial))) > 0.9:
            trial = np.array([0.0, 1.0, 0.0])
        n1 = np.cross(base_unit, trial)
        n1 /= np.linalg.norm(n1)
        n2 = np.cross(base_unit, n1)
        n2 /= np.linalg.norm(n2)
        raw = [
            base_unit,
            -base_unit,
            n1,
            -n1,
            n2,
            -n2,
            base_unit + n1,
            base_unit - n1,
            base_unit + n2,
            base_unit - n2,
            -base_unit + n1,
            -base_unit - n1,
            -base_unit + n2,
            -base_unit - n2,
        ]
        out = []
        for vec in raw:
            norm = float(np.linalg.norm(vec))
            if norm > 1.0e-12:
                out.append(vec / norm)
        golden = math.pi * (3.0 - math.sqrt(5.0))
        for index in range(48):
            z = 1.0 - 2.0 * (index + 0.5) / 48.0
            radius = math.sqrt(max(0.0, 1.0 - z * z))
            theta = golden * index
            out.append(
                np.array(
                    [radius * math.cos(theta), radius * math.sin(theta), z],
                    dtype=float,
                )
            )
        return out

    def endpoint_clearance(
        target_a: np.ndarray,
        target_b: np.ndarray,
        key_a: tuple[int, int],
        key_b: tuple[int, int],
    ) -> float:
        distances = []
        for key, point in selected_branch_points.items():
            if key in {key_a, key_b}:
                continue
            if relaxed_box is None:
                distances.append(float(np.linalg.norm(target_a - point)))
                distances.append(float(np.linalg.norm(target_b - point)))
            else:
                distances.append(
                    float(
                        np.linalg.norm(
                            _periodic_delta(
                                target_a,
                                point,
                                relaxed_box,
                                pbc_dimensions=(
                                    "xyz"
                                    if geometry_mode == "periodic_3d_bulk"
                                    else "xy"
                                ),
                            )
                        )
                    )
                )
                distances.append(
                    float(
                        np.linalg.norm(
                            _periodic_delta(
                                target_b,
                                point,
                                relaxed_box,
                                pbc_dimensions=(
                                    "xyz"
                                    if geometry_mode == "periodic_3d_bulk"
                                    else "xy"
                                ),
                            )
                        )
                    )
                )
        return min(distances) if distances else float("inf")

    for link in links:
        link_id = int(link["link_id"])
        chain_a = int(link["chain_a"])
        chain_b = int(link["chain_b"])
        cu_a = int(link["cu_index_in_chain_a"])
        cu_b = int(link["cu_index_in_chain_b"])
        key_a = (chain_a, cu_a)
        key_b = (chain_b, cu_b)
        point_a = branch_xyz[(chain_a, cu_a)]
        point_b = branch_xyz[(chain_b, cu_b)]
        pbc_dimensions = "xyz" if geometry_mode == "periodic_3d_bulk" else "xy"
        point_b_for_linker = (
            point_a
            + _periodic_delta(
                point_a,
                point_b,
                relaxed_box,
                pbc_dimensions=pbc_dimensions,
            )
            if relaxed_box is not None
            else point_b
        )
        vector = point_b_for_linker - point_a
        distance = float(np.linalg.norm(vector))
        if distance <= target_distance_a_A + target_distance_b_A:
            vector = np.array([1.0, 0.0, 0.0])
            distance = float(np.linalg.norm(vector))
        base_unit = vector / distance
        target_candidates: list[dict[str, Any]] = []
        for candidate_order, candidate_unit in enumerate(
            endpoint_unit_candidates(base_unit)
        ):
            candidate_a = point_a + target_distance_a_A * candidate_unit
            candidate_b = point_b_for_linker - target_distance_b_A * candidate_unit
            clearance = endpoint_clearance(candidate_a, candidate_b, key_a, key_b)
            wall_overflows = np.zeros(2, dtype=float)
            if relaxed_box is not None and geometry_mode != "periodic_3d_bulk":
                lower = DRY2D_XLINK_PLACEMENT_MARGIN_A
                upper = float(relaxed_box[2]) - DRY2D_XLINK_PLACEMENT_MARGIN_A
                target_z = np.array([candidate_a[2], candidate_b[2]], dtype=float)
                wall_overflows = np.maximum(lower - target_z, 0.0) + np.maximum(
                    target_z - upper, 0.0
                )
            target_score = (
                int(np.count_nonzero(wall_overflows > 1.0e-9)),
                round(float(wall_overflows.max(initial=0.0)), 12),
                -clearance,
                candidate_order,
            )
            target_candidates.append(
                {
                    "score": target_score,
                    "candidate_order": candidate_order,
                    "target_a": candidate_a,
                    "target_b": candidate_b,
                    "clearance": clearance,
                    "audit": {
                        "wall_out_of_bounds_endpoint_count": target_score[0],
                        "maximum_wall_overflow_A": target_score[1],
                        "minimum_branch_site_clearance_A": (
                            clearance if math.isfinite(clearance) else None
                        ),
                        "z_margin_A": (
                            DRY2D_XLINK_PLACEMENT_MARGIN_A
                            if relaxed_box is not None
                            and geometry_mode != "periodic_3d_bulk"
                            else None
                        ),
                    },
                }
            )
        target_candidates.sort(key=lambda row: row["score"])
        existing_points = np.array([atom["xyz"] for atom in atoms], dtype=float)
        (
            fitted_linker,
            fitted_linker_audit,
            best_target_audit,
            best_clearance,
        ) = _fit_crosslinker_with_target_fallback(
            target_candidates=target_candidates,
            linker_template=linker_template,
            linker_bonds=linker_bonds,
            linker_elements=linker_elements,
            linker_formal_charges=linker_formal_charges,
            endpoint_names=(linker_atoms[0], linker_atoms[1]),
            existing_points_A=existing_points,
            box_z_A=(
                float(relaxed_box[2])
                if relaxed_box is not None and geometry_mode != "periodic_3d_bulk"
                else None
            ),
            internal_bond_hard_limit_A=(
                experimental_crosslinker_internal_bond_hard_limit_A
            ),
            allow_deferred_repair_initialization=(
                geometry_mode == "dry_2d_membrane"
            ),
        )
        linker_fit_audits.append({"link_id": link_id, **fitted_linker_audit})
        atom_start = serial
        endpoint_serial: dict[str, int] = {}
        for row in grouped["XLINK"]:
            atom_name = row["rtp_atom_name"]
            xyz = fitted_linker[atom_name]
            atoms.append(
                {
                    "serial": serial,
                    "atom_name": atom_name,
                    "residue_name": "XLK",
                    "chain_id": linker_chain,
                    "residue_number": residue_number,
                    "xyz": xyz,
                    "element": row["element"],
                }
            )
            if atom_name in linker_atoms:
                endpoint_serial[atom_name] = serial
            serial += 1
        linker_inventory.append(
            {
                "residue_number": residue_number,
                "link_id": link_id,
                "target_state": "XLINK",
                "residue_name": "XLK",
                "atom_start": atom_start,
                "atom_end": serial - 1,
                "atom_count": serial - atom_start,
            }
        )
        for side, chain, cu_index, linker_atom, target_distance_A in (
            ("A", chain_a, cu_a, linker_atoms[0], target_distance_a_A),
            ("B", chain_b, cu_b, linker_atoms[1], target_distance_b_A),
        ):
            branch_residue = state_to_gromacs_residue(f"CU{cu_index % cu_count_per_cru}_BRANCH")
            branch_atom = branch_atom_by_residue[branch_residue]
            insertion_rows.append(
                {
                    "link_id": link_id,
                    "side": side,
                    "polymer_chain_index": chain,
                    "polymer_chain_id": chain_ids[chain],
                    "polymer_cu_index_in_chain": cu_index,
                    "polymer_residue_number": chain * cus_per_chain + cu_index + 1,
                    "polymer_residue_name": branch_residue,
                    "polymer_atom_name": branch_atom,
                    "polymer_atom_serial": branch_serial[(chain, cu_index)],
                    "linker_residue_number": residue_number,
                    "linker_residue_name": "XLK",
                    "linker_atom_name": linker_atom,
                    "linker_atom_serial": endpoint_serial[linker_atom],
                    "pre_pdb2gmx_distance_A": round(target_distance_A, 4),
                    "non_target_branch_clearance_A": round(best_clearance, 4),
                }
            )
        residue_number += 1

    coords = np.array([atom["xyz"] for atom in atoms])
    if relaxed_box is None:
        minimum = coords.min(axis=0)
        shift = np.array([12.0, 12.0, 12.0]) - minimum
        for atom in atoms:
            atom["xyz"] = atom["xyz"] + shift
        coords = coords + shift
        maximum = coords.max(axis=0)
        box = maximum + np.array([12.0, 12.0, 12.0])
    elif geometry_mode != "periodic_3d_bulk":
        box = relaxed_box.copy()
        z_min = float(coords[:, 2].min())
        z_max = float(coords[:, 2].max())
        if z_min < 0.0 or z_max > float(box[2]):
            z_margin_A = 3.0
            z_shift = z_margin_A - z_min
            for atom in atoms:
                atom["xyz"][2] += z_shift
            coords[:, 2] += z_shift
            box[2] = (z_max - z_min) + 2.0 * z_margin_A
    else:
        # Keep one fixed periodic bulk cell. Linkers may intentionally occupy
        # neighboring images in the PDB used by pdb2gmx; the topology gate
        # reimages every specbond endpoint on xyz before distance matching.
        box = relaxed_box.copy()

    target_slug = "".join(ch if ch.isalnum() else "_" for ch in system_name).strip("_") or "system"
    target_dir = package_dir / (
        "crosslinked_periodic_3d_raw"
        if geometry_mode == "periodic_3d_bulk"
        else "crosslinked_full_2d_raw"
    )
    target_dir.mkdir(parents=True, exist_ok=True)
    pdb_path = target_dir / f"system{target_slug}_{chains}x{cus_per_chain}_x{crosslinks}_raw.pdb"
    lines = [
        (
            f"CRYST1{box[0]:9.3f}{box[1]:9.3f}{box[2]:9.3f}"
            "  90.00  90.00  90.00 P 1           1"
        )
    ]
    previous_chain = atoms[0]["chain_id"]
    previous_serial = 0
    for atom in atoms:
        if atom["chain_id"] != previous_chain:
            lines.append(f"TER   {previous_serial + 1:5d}")
            previous_chain = atom["chain_id"]
        lines.append(
            _pdb_atom_line(
                atom["serial"],
                atom["atom_name"],
                atom["residue_name"],
                atom["chain_id"],
                atom["residue_number"],
                atom["xyz"],
                atom["element"],
            )
        )
        previous_serial = atom["serial"]
    lines.extend([f"TER   {previous_serial + 1:5d}", "END"])
    pdb_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    write_csv_rows(target_dir / "full_residue_inventory.csv", residue_inventory + linker_inventory)
    write_csv_rows(target_dir / "full_crosslink_insertion_map.csv", insertion_rows)

    expected_polymer_residues = chains * cus_per_chain
    residue_counter = collections.Counter(row["residue_name"] for row in residue_inventory + linker_inventory)
    crosslinker_z_bounds_failures = [
        row
        for row in linker_fit_audits
        if not bool(row.get("endpoint_axis_orientation", {}).get("z_bounds_satisfied"))
    ]
    audit = {
        "created_at": utc_timestamp(),
        "phase": (
            "cu_state_periodic_3d_all_atom_raw_build"
            if geometry_mode == "periodic_3d_bulk"
            else "cu_state_full_2d_all_atom_raw_build"
        ),
        "system": system_name,
        "success": (
            len(residue_inventory) == expected_polymer_residues
            and len(linker_inventory) == crosslinks
            and len(insertion_rows) == 2 * crosslinks
            and all(
                row["pre_pdb2gmx_distance_A"]
                == round(float(endpoint_contract[row["side"]]["target_distance_A"]), 4)
                for row in insertion_rows
            )
            and not crosslinker_z_bounds_failures
        ),
        "full_all_atom_membrane_built": True,
        "raw_pdb": str(pdb_path),
        "residue_inventory": str(target_dir / "full_residue_inventory.csv"),
        "crosslink_insertion_map": str(target_dir / "full_crosslink_insertion_map.csv"),
        "atom_count": len(atoms),
        "polymer_residue_count": len(residue_inventory),
        "linker_residue_count": len(linker_inventory),
        "crosslinks": crosslinks,
        "candidate_index": candidate_index,
        "geometry_mode": geometry_mode,
        "pbc_dimensions": pbc_dimensions,
        "special_bond_endpoint_count": len(insertion_rows),
        "crosslinker_endpoint_contract": endpoint_contract,
        "linker_initial_placement": {
            "policy": (
                "natural_fit_then_linker_type_deferred_repair_initialization"
            ),
            "template": linker_template_audit,
            "template_endpoint_distance_A": source_length,
            "arch_height_A": 0.0,
            "pre_cleanup_internal_bond_hard_limit_A": (
                experimental_crosslinker_internal_bond_hard_limit_A
            ),
            "experimental_internal_bond_hard_limit_disabled": (
                experimental_crosslinker_internal_bond_hard_limit_A is None
            ),
            "deferred_repair_initialization_policy_version": (
                CROSSLINKER_DEFERRED_REPAIR_INITIALIZATION_POLICY_VERSION
            ),
            "deferred_repair_initialization_enabled": (
                geometry_mode == "dry_2d_membrane"
            ),
            "deferred_repair_initialization_used_count": sum(
                bool(
                    row.get("full_envelope_target_fallback", {}).get(
                        "deferred_repair_initialization_used"
                    )
                )
                for row in linker_fit_audits
            ),
            "fits": linker_fit_audits,
            "reason": (
                "Fix the RESP-template endpoint atoms at the selected sites and "
                "first attempt a natural UFF-relaxed placement. If natural fitting "
                "fails in dry2d, choose a deterministic initialization from the "
                "linker covalent-graph class and defer arbitrary finite initial "
                "strain to the repair state machine. Only final cleanup and "
                "force-field EM hard gates determine acceptance."
            ),
        },
        "polymer_coordinate_source": relaxed_polymer_coordinate_source,
        "crosslink_distance_policy": (
            "Pairing prefers first-dry relaxed branch endpoint distances close to "
            f"the XLK {linker_atoms[0]}-{linker_atoms[1]} template length plus "
            "the two generated specbond distances."
        ),
        "chains": chains,
        "cus_per_chain": cus_per_chain,
        "box_A": [round(float(value), 4) for value in box],
        "all_atoms_inside_box": bool(np.all(coords >= 0.0) and np.all(coords <= box)),
        "residue_counts": dict(sorted(residue_counter.items())),
        "selector_plan_audit": str(package_dir / "membrane_build_audit.json"),
        "selector_invocation_count": int(plan.get("selector_invocation_count", 0)),
        "selector_invocations_current_run": int(
            plan.get("selector_invocations_current_run", 0)
        ),
        "selector_lifetime_invocation_count": int(
            plan.get(
                "selector_lifetime_invocation_count",
                plan.get("selector_invocation_count", 0),
            )
        ),
        "selector_reused": selector_reused,
        "reused_plan_path": str(package_dir / "membrane_build_audit.json"),
        "provenance_validation": provenance_validation,
        "coordinate_caveat": (
            "Polymer coordinates inherit first-dry relaxed coordinates when available; "
            "XLK coordinates are deterministic endpoint-anchored RESP-template placements "
            "and must still pass pdb2gmx, cleanup, and final QC."
        ),
        "crosslinker_bonded_cleanup_required_count": sum(
            bool(row.get("bonded_cleanup_required")) for row in linker_fit_audits
        ),
        "crosslinker_z_bounds_failure_count": sum(
            not bool(row.get("endpoint_axis_orientation", {}).get("z_bounds_satisfied"))
            for row in linker_fit_audits
        ),
        "crosslinker_z_bounds_passed": not crosslinker_z_bounds_failures,
        "crosslinker_axis_orientation_policy_version": (
            CROSSLINKER_AXIS_ORIENTATION_POLICY_VERSION
        ),
        "crosslinker_target_fallback_policy_version": (
            CROSSLINKER_TARGET_FALLBACK_POLICY_VERSION
        ),
        "crosslinker_z_margin_A": DRY2D_XLINK_PLACEMENT_MARGIN_A,
        "crosslinker_z_bounds_failures": [
            {
                "link_id": row.get("link_id"),
                "orientation": row.get("endpoint_axis_orientation"),
            }
            for row in crosslinker_z_bounds_failures
        ],
        "blocker": (
            "crosslinker_endpoint_axis_wall_orientation_infeasible"
            if crosslinker_z_bounds_failures
            else None
        ),
    }
    write_json(target_dir / "full_raw_build_audit.json", audit)
    write_json(package_dir / "full_raw_build_audit.json", audit)
    return audit
