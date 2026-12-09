from __future__ import annotations

import csv
import collections
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal, InvalidOperation
from pathlib import Path
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from .audit import (
    package_audit_path,
    read_csv_rows,
    read_json,
    resolve_package_audit_path,
    utc_timestamp,
    write_csv_rows,
    write_json,
)
from .boss_linear_nitrile_topology import suppress_boss_linear_nitrile_dihedrals
from .cu_state_bonded_coverage import write_cu_state_bonded_coverage
from .effective_central_bond_topology import (
    install_effective_central_bond_parameters,
)
from .external_tools import resolve_executable, resolve_md_runtime
from .improper_topology_audit import audit as audit_rtp_topology_impropers
from .lammps_acceleration import (
    probe_lammps_acceleration,
    select_lammps_acceleration,
)
from .runtime_resources import validate_build_resources
from .polyconf_dry_builder import (
    DEFAULT_PACKING_MAXIMUM_TRIALS_PER_CHAIN,
    DEFAULT_PACKING_MINIMUM_INTERCHAIN_DISTANCE_NM,
    DEFAULT_PACKING_RANDOM_SEED,
    INITIAL_PACKING_POLICY_VERSION,
    initial_packing_box_preflight,
    load_uncrosslinked_chain_source,
    materialize_uncrosslinked_chain_source,
    pack_uncrosslinked_chains,
)
from .topology import parse_gromacs_topology
from .target_system import (
    audit_target_system_stage,
    build_target_system,
    write_target_system,
)
from .cleanup_engine import CleanupContract, CleanupProfile, run_cleanup_profile
from .fixed_z_box import (
    DRY2D_COUNTERION_PLACEMENT_MARGIN_NM,
    DRY2D_INITIAL_PACKING_MARGIN_NM,
    DRY2D_LAMMPS_WALL_MODEL_VERSION,
    DRY2D_XLINK_PLACEMENT_MARGIN_A,
    DRY2D_WALL_CLEARANCE_POLICY_VERSION,
    FIXED_Z_BOX_POLICY_VERSION,
    audit_gro_wall_clearance,
    audit_gro_residue_wall_margin,
    dry2d_lammps_wall_model,
    enforce_fixed_z_gro,
)
from .gromacs_wall import (
    GROMACS_DRY2D_WALL_POLICY_VERSION,
    preflight_gromacs_wall_contract,
    provision_gromacs_wall_contract,
)
from .gromacs_topology_bundle import (
    TOPOLOGY_BUNDLE_POLICY_VERSION,
    assess_topology_bundle_migration,
    inspect_topology_bundle,
    materialize_topology_bundle,
    migrate_topology_bundle_from_provenance,
)
from .dry2d_resume import (
    RESUME_SEMANTICS_VERSION,
    assess_formal_annealing_dynamics,
    build_dry2d_resume_plan,
    evaluate_completed_first_dry,
    mdp_semantic_sha256,
    topology_semantic_sha256,
)
from .dry2d_stage_resume import (
    COUNTERION_CLEARANCE_ATTEMPTS_NM,
    COUNTERION_INSERTION_POLICY_VERSION,
    evaluate_counterion_resume,
    migrate_counterion_audit,
)
from .dry_membrane_uniformity_qc import (
    STRICT_UNIFORMITY_LIMITS,
    UNIFORMITY_GATE_POLICY_VERSION,
    UNIFORMITY_QC_IMPLEMENTATION_VERSION,
    effective_strict_uniformity_limits,
    strict_uniformity_checks,
    validate_uniformity_qc_provenance,
)
from .ordinary_dry2d import complete_ordinary_dry2d
from .membrane_release import RELEASE_MDP, record_membrane_release, verify_release_copy
from .opls_counterions import (
    BOSS51_COUNTERIONS,
    boss51_counterion_model,
    counterion_count_for_charge,
    ensure_boss51_counterion_forcefield,
    normalize_counterion_species,
    resolve_counterion_species,
)
from .academic_opls_parameterization import (
    SUPPORTED_ACADEMIC_OPLS_BACKENDS,
    backend_root_name,
)
from .membrane_builder import (
    build_all_atom_membrane,
    resolve_membrane_plan,
    write_membrane_plan as _write_membrane_plan,
)
from .v5_balanced_selector import DEFAULT_SELECTOR_DISTANCE_WINDOW_A, SelectorFailure

# Compatibility alias for callers predating the ordinary-workflow module split.
_complete_ordinary_dry2d = complete_ordinary_dry2d
write_membrane_plan = _write_membrane_plan
# Compatibility export retained for callers that imported the historical gate.
INPLANE_RATIO_MAX = float(STRICT_UNIFORMITY_LIMITS["inplane_ratio_max"])

NO_COUNTERION_SPECIES = "NONE"
COUNTERION_CHARGE_TOLERANCE_E = Decimal("0.000001")


# MAINLINE_ROOT contains the installed package's configs and scripts. PROJECT_ROOT
# is retained only to locate large, reference-only regression packages that are
# deliberately not copied into the 20260828 source tree.
MAINLINE_ROOT = Path(__file__).resolve().parents[1]
PROJECT_ROOT = MAINLINE_ROOT.parent
DEFAULT_RUN_ROOT = MAINLINE_ROOT / "runs" / "dry2d_integrated"
SOURCE_PACKAGES = {
    "181": PROJECT_ROOT
    / "crosspargen_20260718"
    / "runs"
    / "system181_2d_membrane_20260814"
    / "package",
    "271": PROJECT_ROOT
    / "crosspargen_20260718"
    / "runs"
    / "system271_2d_membrane_20260815"
    / "package",
    "361": PROJECT_ROOT
    / "crosspargen_20260718"
    / "runs"
    / "system361_2d_membrane_20260815"
    / "package",
}


def _bulk3d_selector_audit_path(package_dir: Path) -> Path:
    membrane_audit = package_dir / "membrane_build_audit.json"
    if membrane_audit.is_file():
        payload = read_json(membrane_audit)
        selected_pairs = (
            payload.get("balance", {})
            .get("bulk3d_selector_audit", {})
            .get("selected_pairs")
        )
        if selected_pairs:
            candidate = (
                Path(str(selected_pairs)).resolve().parent / "selector_audit.json"
            )
            if candidate.is_file():
                return candidate
    candidates = sorted(
        (package_dir / "bulk3d_selector").glob(
            "candidate_*/selector_audit.json"
        )
    )
    if len(candidates) == 1:
        return candidates[0].resolve()
    return package_dir / "bulk3d_selector" / "selector_audit.json"

REQUIRED_ROOT_FILES = (
    "normalized_chemical_input.json",
    "chemical_input_audit.json",
    "copolymer_input_package_summary.json",
    "residue_state_plan.json",
    "resp_cap_audit.json",
    "cu_state_projected_atom_types.csv",
    "cu_state_projected_atom_types_audit.json",
    "cu_state_residue_charge_table.csv",
    "cu_state_resp_fit_audit.json",
    "cu_state_constrained_resp_charges.json",
    "cu_state_rounded_residue_resp_charges.json",
    "parameter_readiness_audit.json",
)

OPTIONAL_ROOT_FILES = (
    "cu_state_bonded_coverage.csv",
    "cu_state_bonded_coverage.json",
    "cu_state_resp_bonded_coverage_gate_audit.json",
    "ordinary_typing_model_graph.json",
    "ordinary_typing_model_audit.json",
    "parameter_completeness_audit.json",
    "system181_current_resp_topology_parameter_probe_audit.json",
    "system181_topology_parameter_probe_audit.json",
    "polyconf_topology_probe_audit.json",
)

REQUIRED_DIRS = (
    "cru_neighborhood_typing",
    "cu_state_forcefield",
    "cu_state_resp_models",
    "generated_forcefield",
)

OPTIONAL_DIRS = ("uncrosslinked_chain_source",)


def run_dry2d_bonded_coverage_gate(package_dir: Path) -> dict[str, Any]:
    """Recompute the chemistry gate before any expensive dry-film dynamics."""

    package_dir = package_dir.resolve()
    normalized_path = package_dir / "normalized_chemical_input.json"
    normalized = read_json(normalized_path) if normalized_path.is_file() else {}
    academic_backend = normalized.get("force_field_backend")
    if academic_backend in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        backend_root = backend_root_name(str(academic_backend))
        audit_path = package_dir / backend_root / f"{backend_root}_audit.json"
        package_audit = read_json(audit_path) if audit_path.is_file() else {}
        forcefield_dirs = _forcefield_dirs(package_dir / "generated_forcefield")
        forcefield_dir = forcefield_dirs[0] if len(forcefield_dirs) == 1 else None
        required_files = (
            "forcefield.itp",
            "ffnonbonded.itp",
            "ffbonded.itp",
            "aminoacids.rtp",
            "specbond.dat",
        )
        missing_files = [
            name
            for name in required_files
            if forcefield_dir is None or not (forcefield_dir / name).is_file()
        ]
        isolation = package_audit.get("source_isolation_gate", {})
        accepted = bool(
            package_audit.get("success")
            and package_audit.get("production_ready")
            and isolation.get("accepted")
            and not package_audit.get("stock_gromacs_parameters_used")
            and forcefield_dir is not None
            and not missing_files
        )
        gate = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_bonded_parameter_coverage_gate",
            "accepted": accepted,
            "backend": academic_backend,
            "coverage_recomputed": False,
            "coverage_policy": (
                f"{academic_backend} package/source-isolation preflight; exact "
                "interaction and 1-4 coverage is recomputed after pdb2gmx."
            ),
            "academic_opls_package_audit": str(audit_path),
            "forcefield_dir": str(forcefield_dir) if forcefield_dir else None,
            "forcefield_directory_count": len(forcefield_dirs),
            "missing_forcefield_files": missing_files,
            "source_isolation_gate": isolation,
            "unresolved_unique_requirement_count": 0 if accepted else None,
            "unresolved_requirements": [],
            "reason": (
                f"{academic_backend} explicit package passed preflight."
                if accepted
                else f"{academic_backend} package or source-isolation preflight failed."
            ),
        }
        write_json(package_dir / "dry2d_bonded_coverage_gate_audit.json", gate)
        return gate
    try:
        coverage = write_cu_state_bonded_coverage(package_dir)
        error = ""
    except (FileNotFoundError, RuntimeError, ValueError) as exc:
        coverage = {}
        error = f"{type(exc).__name__}: {exc}"
    accepted = bool(coverage.get("accepted"))
    gate = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_pre_dynamics_bonded_coverage_gate",
        "accepted": accepted,
        "blocked_before_uncrosslinked_build_and_relaxation": not accepted,
        "coverage_audit": str(package_dir / "cu_state_bonded_coverage.json"),
        "coverage_recomputed": bool(coverage),
        "coverage_error": error,
        "unresolved_unique_requirement_count": int(
            coverage.get("unresolved_unique_requirement_count", 0)
        ),
        "unresolved_requirements": coverage.get("unresolved_requirements", []),
        "reason": (
            "All typed bonded classes are covered."
            if accepted
            else "Typed bonded classes remain unresolved; dry2d dynamics are blocked."
        ),
    }
    write_json(package_dir / "dry2d_bonded_coverage_gate_audit.json", gate)
    return gate


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _package_audit_path(package_dir: Path, path: Path) -> str:
    """Serialize package-owned paths without binding audits to a job node."""

    root = package_dir.resolve()
    resolved = path.resolve()
    if resolved.is_relative_to(root):
        return package_audit_path(root, resolved)
    return str(resolved)


def _resolve_package_audit_path(package_dir: Path, value: str | Path) -> Path:
    """Resolve a package-relative audit path and reject relative traversal."""

    return resolve_package_audit_path(package_dir, value)


def _forcefield_dirs(generated_root: Path) -> list[Path]:
    return sorted(path for path in generated_root.glob("*.ff") if path.is_dir())


def _stage_optimized_resp_geometries(
    source: Path,
    package_dir: Path,
) -> list[dict[str, Any]]:
    """Copy only the QM geometry evidence needed to rebuild chain templates."""

    source_root = source / "cu_state_qm"
    if not source_root.is_dir():
        return []

    staged: list[dict[str, Any]] = []
    for source_audit in sorted(source_root.glob("*/model_execution_audit.json")):
        model_id = source_audit.parent.name
        payload = read_json(source_audit)
        recorded = payload.get("optimized_geometry")
        row: dict[str, Any] = {
            "model_id": model_id,
            "source_audit": str(source_audit),
            "recorded_geometry": str(recorded) if recorded else None,
            "copied": False,
        }
        if not recorded:
            row["reason"] = "model execution audit does not record optimized_geometry"
            staged.append(row)
            continue

        source_geometry = Path(str(recorded)).expanduser()
        if source_geometry.is_absolute():
            candidates = [source_geometry]
        else:
            candidates = [source_audit.parent / source_geometry]
            candidates.extend(parent / source_geometry for parent in source.parents)
            candidates.extend(
                source_audit.parent / backend / "optimized.xyz"
                for backend in (
                    "gpu4pyscf",
                    "gpu4pyscf_ao_direct",
                    "pyscf_cpu",
                    "pyscf",
                )
            )
        source_geometry = next(
            (candidate.resolve() for candidate in candidates if candidate.is_file()),
            candidates[0].resolve(),
        )
        if not source_geometry.is_file():
            row["reason"] = "recorded optimized geometry is missing"
            row["source_geometry"] = str(source_geometry)
            staged.append(row)
            continue

        target_model = package_dir / "cu_state_qm" / model_id
        target_model.mkdir(parents=True, exist_ok=True)
        target_geometry = target_model / "optimized.xyz"
        target_audit = target_model / "model_execution_audit.json"
        if not target_geometry.exists():
            shutil.copy2(source_geometry, target_geometry)
        portable_payload = dict(payload)
        portable_payload["optimized_geometry"] = target_geometry.name
        portable_payload["staged_geometry_source"] = str(source_geometry)
        if not target_audit.exists():
            write_json(target_audit, portable_payload)
        row.update(
            {
                "copied": True,
                "source_geometry": str(source_geometry),
                "target_geometry": str(target_geometry),
                "target_audit": str(target_audit),
                "sha256": _sha256(target_geometry),
            }
        )
        staged.append(row)
    return staged


def _copy_required_package(source: Path, package_dir: Path, *, system: str) -> dict[str, Any]:
    if not source.is_dir():
        raise FileNotFoundError(source)
    package_dir.mkdir(parents=True, exist_ok=True)
    copied_files: list[dict[str, Any]] = []
    missing_files: list[str] = []
    for name in REQUIRED_ROOT_FILES:
        src = source / name
        dst = package_dir / name
        if not src.is_file():
            missing_files.append(name)
            continue
        if not dst.exists():
            shutil.copy2(src, dst)
        copied_files.append(
            {
                "relative_path": name,
                "source": str(src),
                "target": str(dst),
                "sha256": _sha256(dst),
            }
        )
    optional_files: list[dict[str, Any]] = []
    for name in OPTIONAL_ROOT_FILES:
        src = source / name
        dst = package_dir / name
        if not src.is_file():
            continue
        if not dst.exists():
            shutil.copy2(src, dst)
        optional_files.append(
            {
                "relative_path": name,
                "source": str(src),
                "target": str(dst),
                "sha256": _sha256(dst),
            }
        )
    normalized_path = source / "normalized_chemical_input.json"
    normalized = read_json(normalized_path) if normalized_path.is_file() else {}
    required_dirs = REQUIRED_DIRS
    academic_backend = normalized.get("force_field_backend")
    if academic_backend in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        backend_root = backend_root_name(str(academic_backend))
        required_dirs = (
            "cru_neighborhood_typing",
            "cu_state_resp_models",
            backend_root,
            "generated_forcefield",
        )
    copied_dirs: list[dict[str, Any]] = []
    for name in required_dirs:
        src = source / name
        dst = package_dir / name
        if not src.is_dir():
            raise FileNotFoundError(src)
        if not dst.exists():
            shutil.copytree(src, dst, symlinks=True)
        copied_dirs.append(
            {
                "relative_path": name,
                "source": str(src),
                "target": str(dst),
            }
        )
    optional_dirs: list[dict[str, Any]] = []
    for name in OPTIONAL_DIRS:
        src = source / name
        dst = package_dir / name
        if not src.is_dir():
            continue
        if not dst.exists():
            shutil.copytree(src, dst, symlinks=True)
        optional_dirs.append(
            {
                "relative_path": name,
                "source": str(src),
                "target": str(dst),
            }
        )

    # Always retain the minimal optimized geometry evidence. A packaged chain
    # may target one DP, while later dry2d/bulk3d builds are allowed to request
    # another DP and regenerate the chain without rerunning QM.
    optimized_resp_geometries = _stage_optimized_resp_geometries(
        source, package_dir
    )

    generated_root = package_dir / "generated_forcefield"
    ff_dirs = _forcefield_dirs(generated_root)
    accepted = not missing_files and len(ff_dirs) == 1
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_integrated_rtp_forcefield_reuse",
        "system": system,
        "source_package": str(source),
        "staged_package": str(package_dir),
        "copied_files": copied_files,
        "optional_files": optional_files,
        "copied_dirs": copied_dirs,
        "optional_dirs": optional_dirs,
        "optimized_resp_geometries": optimized_resp_geometries,
        "missing_files": missing_files,
        "force_field_backend": normalized.get("force_field_backend"),
        "required_dirs": list(required_dirs),
        "forcefield_dirs": [str(path) for path in ff_dirs],
        "accepted": accepted,
        "non_overwrite_policy": (
            "Files are staged under the dry2d_integrated run root; historical "
            "181/271/361 package directories are not modified."
        ),
    }
    write_json(package_dir / "rtp_forcefield_reuse_audit.json", audit)
    return audit



def _chain_ids(count: int) -> str:
    alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
    if count > len(alphabet):
        raise ValueError(f"PDB output supports at most {len(alphabet)} chains")
    return alphabet[:count]


def _state_for_uncrosslinked_cu(cu_index: int, cus_per_chain: int, cu_count_per_cru: int) -> str:
    cu_in_cru = cu_index % cu_count_per_cru
    if cu_index == 0:
        return "CU0_START"
    if cu_index == cus_per_chain - 1:
        return f"CU{cu_count_per_cru - 1}_END"
    return f"CU{cu_in_cru}_NORMAL"



def build_uncrosslinked_dry_membrane(
    package_dir: Path,
    *,
    chains: int,
    cus_per_chain: int,
    box_height_nm: float = 12.0,
    candidate_index: int = 0,
    geometry_mode: str = "dry_2d_membrane",
    box_nm: tuple[float, float, float] | None = None,
    target_system_fingerprint: str | None = None,
) -> dict[str, Any]:
    """Build the dry source box from an audited package-local PolyConf chain."""
    package_dir = package_dir.resolve()
    audit_path = package_dir / "uncrosslinked_dry_build_audit.json"
    out_dir = package_dir / "uncrosslinked_dry_membrane"
    out_dir.mkdir(parents=True, exist_ok=True)
    try:
        try:
            source = load_uncrosslinked_chain_source(package_dir)
            source_materialized = False
            if int(source["chain_audit_payload"].get("residue_count", -1)) != int(
                cus_per_chain
            ):
                requested_box = box_nm or (
                    34.643224,
                    34.643224,
                    float(box_height_nm),
                )
                shutil.rmtree(package_dir / "uncrosslinked_chain_source")
                source = materialize_uncrosslinked_chain_source(
                    package_dir,
                    system=str(source.get("system") or package_dir.name),
                    cus_per_chain=cus_per_chain,
                    box_nm=requested_box,
                    random_seed=42 + 1009 * int(candidate_index),
                )
                source_materialized = True
        except (FileNotFoundError, RuntimeError, ValueError, KeyError):
            requested_box = box_nm or (
                34.643224,
                34.643224,
                float(box_height_nm),
            )
            source = materialize_uncrosslinked_chain_source(
                package_dir,
                system=str(
                    read_json(package_dir / "residue_state_plan.json").get(
                        "polymer", package_dir.name
                    )
                ),
                cus_per_chain=cus_per_chain,
                box_nm=requested_box,
                random_seed=42 + 1009 * int(candidate_index),
            )
            source_materialized = True
        source_audit = source["chain_audit_payload"]
        source_cus = int(source_audit.get("residue_count", -1))
        if source_cus != cus_per_chain:
            raise ValueError(
                f"Validated chain source has {source_cus} CUs, but dry2d-build "
                f"requested --cus-per-chain {cus_per_chain}"
            )

        pbc_dimensions = (
            "xyz" if geometry_mode == "periodic_3d_bulk" else "xy"
        )
        z_wall_clearance_nm = (
            0.0
            if geometry_mode == "periodic_3d_bulk"
            else DRY2D_INITIAL_PACKING_MARGIN_NM
        )
        packing_preflight = initial_packing_box_preflight(
            chain_pdb=Path(source["chain_pdb_path"]),
            chain_count=chains,
            box_height_nm=float(box_height_nm),
            pbc_dimensions=pbc_dimensions,
            z_wall_clearance_nm=z_wall_clearance_nm,
            minimum_interchain_distance_nm=(
                DEFAULT_PACKING_MINIMUM_INTERCHAIN_DISTANCE_NM
            ),
            requested_box_nm=(
                tuple(float(value) for value in box_nm)
                if box_nm is not None
                else None
            ),
            box_source=("explicit_cli" if box_nm is not None else None),
        )
        packing_preflight["source_contract_box"] = source.get("legacy_box_nm")
        packing_preflight["source_contract_box_provenance"] = source.get(
            "box_provenance"
        )
        packing_preflight["source_contract_box_ignored"] = bool(
            source.get("legacy_box_nm") is not None
        )
        packing_preflight_path = package_dir / "initial_packing_box_preflight.json"
        write_json(packing_preflight_path, packing_preflight)
        if not packing_preflight["accepted"]:
            raise ValueError(
                "Initial packing box preflight failed: "
                + "; ".join(str(value) for value in packing_preflight["failures"])
            )
        effective_box_nm = tuple(
            float(value) for value in packing_preflight["box_nm"]
        )
        output_gro = out_dir / "uncrosslinked_dry_membrane.gro"
        output_pdb = out_dir / "uncrosslinked_dry_membrane.pdb"
        existing = read_json(audit_path) if audit_path.is_file() else {}
        recorded_box = existing.get("box_nm") or [
            float(value) / 10.0 for value in existing.get("box_A", [])
        ]
        output_hashes = existing.get("output_sha256", {})
        configuration_compatible = bool(
            existing.get("accepted")
            and int(existing.get("chain_count", -1)) == int(chains)
            and int(existing.get("cus_per_chain", -1)) == int(cus_per_chain)
            and int(existing.get("candidate_index", -1)) == int(candidate_index)
            and existing.get("geometry_mode") == geometry_mode
            and existing.get("pbc_dimensions") == pbc_dimensions
            and int(existing.get("random_seed", -1))
            == DEFAULT_PACKING_RANDOM_SEED
            and existing.get("chain_source_pdb_sha256")
            == source["chain_pdb_sha256"]
            and len(recorded_box) == 3
            and all(
                abs(float(left) - float(right)) <= 1.0e-6
                for left, right in zip(recorded_box, effective_box_nm)
            )
            and existing.get("initial_packing_box_preflight", {}).get(
                "packing_policy_version"
            )
            == INITIAL_PACKING_POLICY_VERSION
            and existing.get("target_system_fingerprint")
            in (None, target_system_fingerprint)
        )
        outputs_compatible = bool(
            output_gro.is_file()
            and output_pdb.is_file()
            and (
                not output_hashes
                or (
                    output_hashes.get("gro") == _sha256(output_gro)
                    and output_hashes.get("pdb") == _sha256(output_pdb)
                )
            )
        )
        if configuration_compatible and outputs_compatible:
            canonical_paths = {
                "pdb": _package_audit_path(package_dir, output_pdb),
                "gro": _package_audit_path(package_dir, output_gro),
                "output_pdb": _package_audit_path(package_dir, output_pdb),
                "output_gro": _package_audit_path(package_dir, output_gro),
                "chain_pdb": _package_audit_path(
                    package_dir, Path(source["chain_pdb_path"])
                ),
                "chain_audit": _package_audit_path(
                    package_dir, Path(source["chain_audit_path"])
                ),
                "chain_source_contract": _package_audit_path(
                    package_dir, Path(source["contract"])
                ),
                "packing_preflight_audit": _package_audit_path(
                    package_dir,
                    out_dir / "uncrosslinked_dry_membrane.packing_preflight.json"
                ),
                "initial_packing_box_preflight_audit": _package_audit_path(
                    package_dir, packing_preflight_path
                ),
                "residue_inventory": _package_audit_path(
                    package_dir,
                    out_dir / "uncrosslinked_residue_inventory.csv"
                ),
            }
            previous_paths = {
                key: existing.get(key)
                for key, value in canonical_paths.items()
                if existing.get(key) != value
            }
            migrated_initial_preflight = {
                **dict(existing.get("initial_packing_box_preflight", {})),
                "chain_pdb": canonical_paths["chain_pdb"],
            }
            migrated_packing_preflight = {
                **dict(existing.get("packing_preflight", {})),
                "chain_pdb": canonical_paths["chain_pdb"],
            }
            migrated = {
                **existing,
                **canonical_paths,
                "initial_packing_box_preflight": migrated_initial_preflight,
                "packing_preflight": migrated_packing_preflight,
                "target_system_fingerprint": target_system_fingerprint,
                "output_sha256": {
                    "gro": _sha256(output_gro),
                    "pdb": _sha256(output_pdb),
                },
                "resume_semantics_version": RESUME_SEMANTICS_VERSION,
                "reused_existing_completed_stage": True,
                "resume_status": (
                    "migrated_valid"
                    if previous_paths or not output_hashes
                    else "valid"
                ),
                "resume_path_migration": {
                    "accepted": True,
                    "created_at": utc_timestamp(),
                    "reason": (
                        "Canonical package-local outputs passed recorded SHA256 "
                        "validation; paths were serialized relative to package_dir."
                    ),
                    "previous_paths": previous_paths,
                    "canonical_paths": canonical_paths,
                    "output_hashes_verified": bool(output_hashes),
                },
            }
            write_json(audit_path, migrated)
            return migrated
        packing = pack_uncrosslinked_chains(
            system=str(source.get("system") or source_audit.get("system") or "CrossParGen"),
            chain_pdb=Path(source["chain_pdb_path"]),
            chain_audit=Path(source["chain_audit_path"]),
            output_gro=output_gro,
            output_pdb=output_pdb,
            chain_count=chains,
            cus_per_chain=cus_per_chain,
            box_nm=effective_box_nm,
            minimum_interchain_distance_nm=(
                DEFAULT_PACKING_MINIMUM_INTERCHAIN_DISTANCE_NM
            ),
            maximum_trials_per_chain=DEFAULT_PACKING_MAXIMUM_TRIALS_PER_CHAIN,
            random_seed=DEFAULT_PACKING_RANDOM_SEED,
            pbc_dimensions=pbc_dimensions,
            z_wall_clearance_nm=z_wall_clearance_nm,
        )

        normalized = read_json(package_dir / "normalized_chemical_input.json")
        cu_count_per_cru = len(normalized["ordered_CU"])
        residue_sequence = source_audit.get("residue_sequence")
        legacy_sequence = source_audit.get("sequence")
        if (
            residue_sequence is not None
            and legacy_sequence is not None
            and residue_sequence != legacy_sequence
        ):
            raise ValueError("Validated chain audit has conflicting residue sequences")
        source_sequence = [
            str(value)
            for value in (
                residue_sequence if residue_sequence is not None else legacy_sequence or []
            )
        ]
        if len(source_sequence) != cus_per_chain:
            raise ValueError("Validated chain audit does not contain one residue state per CU")

        atom_counts: dict[int, int] = collections.Counter()
        for line in Path(source["chain_pdb_path"]).read_text(encoding="ascii").splitlines():
            if line.startswith(("ATOM  ", "HETATM")):
                atom_counts[int(line[22:26])] += 1
        residue_rows: list[dict[str, Any]] = []
        atom_start = 1
        for chain_index in range(chains):
            for cu_index, residue_name in enumerate(source_sequence):
                source_residue_number = cu_index + 1
                atom_count = atom_counts[source_residue_number]
                residue_number = chain_index * cus_per_chain + source_residue_number
                state = _state_for_uncrosslinked_cu(
                    cu_index, cus_per_chain, cu_count_per_cru
                )
                residue_rows.append(
                    {
                        "residue_number": residue_number,
                        "chain_index": chain_index,
                        "chain_id": _chain_ids(chains)[chain_index],
                        "cu_index_in_chain": cu_index,
                        "cu_index_in_cru": cu_index % cu_count_per_cru,
                        "target_state": state,
                        "residue_name": residue_name,
                        "atom_start": atom_start,
                        "atom_end": atom_start + atom_count - 1,
                        "atom_count": atom_count,
                    }
                )
                atom_start += atom_count
        inventory_path = out_dir / "uncrosslinked_residue_inventory.csv"
        write_csv_rows(inventory_path, residue_rows)

        portable_chain_pdb = _package_audit_path(
            package_dir, Path(source["chain_pdb_path"])
        )
        portable_initial_preflight = {
            **packing_preflight,
            "chain_pdb": portable_chain_pdb,
        }
        portable_packing_preflight = {
            **dict(packing.get("packing_preflight", {})),
            "chain_pdb": portable_chain_pdb,
        }

        audit = {
            **packing,
            "created_at": utc_timestamp(),
            "phase": (
                "bulk3d_uncrosslinked_chain_build"
                if geometry_mode == "periodic_3d_bulk"
                else "dry2d_uncrosslinked_chain_build"
            ),
            "geometry_mode": geometry_mode,
            "construction_mode": "validated_polyconf_rigid_chain_packing",
            "candidate_index": candidate_index,
            "pdb": _package_audit_path(package_dir, output_pdb),
            "gro": _package_audit_path(package_dir, output_gro),
            "output_pdb": _package_audit_path(package_dir, output_pdb),
            "output_gro": _package_audit_path(package_dir, output_gro),
            "chain_pdb": portable_chain_pdb,
            "chain_audit": _package_audit_path(
                package_dir, Path(source["chain_audit_path"])
            ),
            "box_A": [10.0 * value for value in effective_box_nm],
            "box_provenance": packing_preflight["box_provenance"],
            "initial_packing_box_preflight": portable_initial_preflight,
            "packing_preflight": portable_packing_preflight,
            "packing_preflight_audit": _package_audit_path(
                package_dir,
                out_dir / "uncrosslinked_dry_membrane.packing_preflight.json",
            ),
            "initial_packing_box_preflight_audit": _package_audit_path(
                package_dir, packing_preflight_path
            ),
            "residue_inventory": _package_audit_path(package_dir, inventory_path),
            "chain_source_contract": _package_audit_path(
                package_dir, Path(source["contract"])
            ),
            "chain_source_pdb_sha256": source["chain_pdb_sha256"],
            "chain_source_materialized_by_dry2d_build": source_materialized,
            "deprecated_synthetic_coordinate_builder_used": False,
            "target_system_fingerprint": target_system_fingerprint,
            "output_sha256": {
                "gro": _sha256(output_gro),
                "pdb": _sha256(output_pdb),
            },
            "resume_semantics_version": RESUME_SEMANTICS_VERSION,
        }
    except Exception as exc:
        audit = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_uncrosslinked_chain_build",
            "accepted": False,
            "blocked": True,
            "construction_mode": "validated_polyconf_rigid_chain_packing",
            "blocker": str(exc),
            "deprecated_synthetic_coordinate_builder_used": False,
        }
    write_json(audit_path, audit)
    return audit


def _set_gro_box_from_audit(gro_path: Path, box_a: list[float] | tuple[float, ...]) -> None:
    lines = gro_path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Invalid GRO file: {gro_path}")
    box_nm = [float(value) / 10.0 for value in box_a[:3]]
    lines[-1] = f"{box_nm[0]:10.5f}{box_nm[1]:10.5f}{box_nm[2]:10.5f}"
    gro_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def adopt_shared_first_dry_relaxation(
    source_package: Path,
    target_package: Path,
) -> dict[str, Any]:
    """Stage one accepted uncrosslinked membrane for another network candidate."""
    source_package = source_package.resolve()
    target_package = target_package.resolve()
    source_audit_path = source_package / "first_dry_relaxation_audit.json"
    if not source_audit_path.is_file():
        raise FileNotFoundError(source_audit_path)
    source_audit = read_json(source_audit_path)
    if not source_audit.get("accepted"):
        raise ValueError(f"Shared first-dry source is not accepted: {source_audit_path}")

    source_structure = _resolve_package_audit_path(
        source_package, str(source_audit.get("relaxed_structure", ""))
    )
    source_topology = _resolve_package_audit_path(
        source_package, str(source_audit.get("relaxed_topology", ""))
    )
    if not source_structure.is_file() or not source_topology.is_file():
        raise FileNotFoundError(
            "Accepted shared first-dry audit does not reference an existing "
            f"structure and topology: {source_structure} {source_topology}"
        )

    target_workdir = target_package / "first_dry_relaxation"
    target_workdir.mkdir(parents=True, exist_ok=True)
    target_structure = target_workdir / "first_dry_post_em.gro"
    target_topology = target_workdir / "topol.top"
    if target_structure.is_file() and _sha256(target_structure) != _sha256(
        source_structure
    ):
        raise ValueError(
            "Refusing to replace a different first-dry candidate input: "
            f"{target_structure}"
        )
    if not target_structure.is_file():
        shutil.copy2(source_structure, target_structure)
    topology_bundle = materialize_topology_bundle(
        source_topology,
        target_topology,
        resolver_roots=[source_package / "generated_forcefield"],
        audit_path=target_workdir / "shared_first_dry_topology_bundle_audit.json",
        stage="shared_first_dry_topology_bundle",
    )

    reuse = {
        "created_at": utc_timestamp(),
        "phase": "shared_first_dry_relaxation_reuse",
        "accepted": True,
        "source_package": str(source_package),
        "source_audit": str(source_audit_path),
        "source_structure": str(source_structure),
        "source_structure_sha256": _sha256(source_structure),
        "source_topology": str(source_topology),
        "source_topology_sha256": _sha256(source_topology),
        "target_package": str(target_package),
        "target_structure": str(target_structure),
        "target_structure_sha256": _sha256(target_structure),
        "target_topology": str(target_topology),
        "target_topology_sha256": _sha256(target_topology),
        "topology_bundle": topology_bundle,
        "reason": (
            "Crosslink-network candidates share one accepted uncrosslinked dry "
            "membrane and its complete local topology include closure so "
            "candidate_index changes only the selected network."
        ),
    }
    target_audit = {
        **source_audit,
        "relaxed_structure": _package_audit_path(target_package, target_structure),
        "relaxed_topology": _package_audit_path(target_package, target_topology),
        "reused_existing_completed_stage": True,
        "shared_first_dry_reuse_audit": str(
            target_package / "first_dry_reuse_audit.json"
        ),
    }
    write_json(target_package / "first_dry_reuse_audit.json", reuse)
    write_json(target_package / "first_dry_relaxation_audit.json", target_audit)
    return target_audit


def _run_academic_opls_topology_gate(
    package_dir: Path,
    topology_dir: Path,
    *,
    topology_path: Path | None = None,
    allowed_non_rtp_rows: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    normalized_path = package_dir / "normalized_chemical_input.json"
    normalized = read_json(normalized_path) if normalized_path.is_file() else {}
    backend = normalized.get("force_field_backend")
    if backend not in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        return {
            "accepted": True,
            "applied": False,
            "reason": "package_is_not_current_academic_opls",
        }
    backend_root = backend_root_name(str(backend))
    full_audit = package_dir / backend_root / f"{backend_root}_audit.json"
    if not full_audit.is_file():
        return {
            "accepted": False,
            "applied": False,
            "backend": backend,
            "reason": "academic_opls_package_audit_missing",
            "expected_audit": str(full_audit),
        }

    from .ligpargen_full import enforce_explicit_ligpargen_topology

    topol = topology_path or (topology_dir / "topol.top")
    topology_paths = [topol]
    top_text = topol.read_text(encoding="utf-8", errors="ignore")
    topology_paths.extend(
        topology_dir / match
        for match in re.findall(
            r'^\s*#include\s+"(topol_[^"]+\.itp)"', top_text, re.MULTILINE
        )
        if (topology_dir / match).is_file()
    )
    ff_dir = _single_forcefield_dir(package_dir)
    projection_root = package_dir / backend_root
    projection_path = projection_root / "crosslinked_atom_projection.csv"
    if not projection_path.is_file():
        projection_path = projection_root / "atom_projection.csv"
    audit = enforce_explicit_ligpargen_topology(
        topology_paths,
        rtp_path=ff_dir / "aminoacids.rtp",
        bonded_path=ff_dir / "ffbonded.itp",
        atom_projection_path=projection_path,
        audit_path=topology_dir / f"{backend_root}_explicit_topology_gate.json",
        backend=str(backend),
        allowed_non_rtp_interactions=(
            {topol: allowed_non_rtp_rows} if allowed_non_rtp_rows else None
        ),
    )
    audit["applied"] = True
    return audit


# Compatibility alias retained for callers written before boss-direct existed.
_run_ligpargen_full_topology_gate = _run_academic_opls_topology_gate


def write_first_relaxation_plan(
    package_dir: Path,
    *,
    unlinked_audit: dict[str, Any] | None = None,
    execute: bool = False,
    gmx_executable: str = "gmx",
    ntomp: int = 8,
    request_gpu: bool = True,
    initial_cleanup_contract: CleanupContract | None = None,
    cleanup_system: str = "system",
    cleanup_jobs: int = 32,
    lammps_command: str | None = None,
    lammps_cpu_command: str | None = None,
    mpiexec_command: str = "mpiexec",
    lammps_acceleration: str = "auto",
    lammps_gpu_id: int = 0,
    lammps_gpu_architecture: str | None = None,
    lammps_ranks: int = 8,
    lammps_gpu_ranks: int = 1,
    lammps_kokkos_threads: int = 1,
    geometry_mode: str = "dry_2d_membrane",
    target_box_height_nm: float | None = None,
    expected_target_fingerprint: str | None = None,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    out_dir = package_dir / "first_dry_relaxation"
    em_mdp = out_dir / "first_dry_em.mdp"
    anneal_mdp = out_dir / "first_dry_annealing_11ns.mdp"
    bulk3d_mode = geometry_mode == "periodic_3d_bulk"
    validated_em = MAINLINE_ROOT / "configs" / (
        "first_bulk3d_opt.mdp" if bulk3d_mode else "first_dry_opt.mdp"
    )
    validated_anneal = MAINLINE_ROOT / "configs" / (
        "first_bulk3d_annealing_11ns.mdp"
        if bulk3d_mode
        else "first_dry_annealing_11ns.mdp"
    )
    if not validated_em.is_file() or not validated_anneal.is_file():
        raise FileNotFoundError(
            f"Validated first-dry MDP files are missing: {validated_em} {validated_anneal}"
        )
    accepted_unlinked = bool(unlinked_audit and unlinked_audit.get("accepted"))
    recorded_input_pdb = unlinked_audit.get("pdb") if unlinked_audit else None
    if accepted_unlinked and recorded_input_pdb:
        input_pdb = _resolve_package_audit_path(package_dir, recorded_input_pdb)
    elif execute and accepted_unlinked:
        raise ValueError("Accepted unlinked audit does not record its input PDB")
    else:
        input_pdb = None
    input_pdb_sha256 = _sha256(input_pdb) if input_pdb and input_pdb.is_file() else None
    completed_stage = evaluate_completed_first_dry(
        package_dir,
        input_pdb=input_pdb,
        expected_em_mdp=validated_em,
        expected_anneal_mdp=validated_anneal,
        geometry_mode=geometry_mode,
        target_box_height_nm=target_box_height_nm,
        expected_target_fingerprint=expected_target_fingerprint,
    )
    if completed_stage["reusable"]:
        existing_audit_path = package_dir / "first_dry_relaxation_audit.json"
        existing_audit = read_json(existing_audit_path)
        wall_migration: dict[str, Any] = {
            "accepted": True,
            "applied": False,
            "reason": "periodic_3d_bulk_has_no_walls",
        }
        if not bulk3d_mode:
            ff_dir = _single_forcefield_dir(package_dir)
            wall_migration = provision_gromacs_wall_contract(
                Path(str(completed_stage["topology"])),
                mdp_paths=[em_mdp, anneal_mdp],
                require_wall=True,
                forcefield_dir=ff_dir,
                audit_path=out_dir / "first_dry_resume_wall_migration_audit.json",
                stage="first_dry_completed_stage_resume_migration",
            )
        completed_stage = evaluate_completed_first_dry(
            package_dir,
            input_pdb=input_pdb,
            expected_em_mdp=validated_em,
            expected_anneal_mdp=validated_anneal,
            geometry_mode=geometry_mode,
            target_box_height_nm=target_box_height_nm,
            expected_target_fingerprint=expected_target_fingerprint,
        )
        if not completed_stage["reusable"]:
            raise RuntimeError(
                "Completed first-dry stage failed semantic validation after wall "
                "contract migration; no dynamics were started"
            )
        migration_audit = {
            "created_at": utc_timestamp(),
            "phase": "first_dry_completed_stage_semantic_resume",
            "accepted": True,
            "status": completed_stage["status"],
            "reason": (
                "Validated terminal post-EM coordinates, atom order, fixed box, "
                "physical MDP semantics, expanded topology semantics, and wall contract."
            ),
            "completed_stage_validation": completed_stage,
            "wall_contract_migration": wall_migration,
            "checkpoint_required": False,
            "expensive_dynamics_restarted": False,
        }
        migration_path = out_dir / "first_dry_resume_migration_audit.json"
        write_json(migration_path, migration_audit)
        migrated = {
            **existing_audit,
            "target_system_fingerprint": expected_target_fingerprint,
            "resume_semantics": completed_stage["resume_semantics"],
            "resume_status": completed_stage["status"],
            "reused_existing_completed_stage": True,
            "reused_existing_audit": str(existing_audit_path),
            "resume_migration_audit": str(migration_path),
            "wall_atomtype_overlay": wall_migration,
            "relaxed_structure": _package_audit_path(
                package_dir, Path(str(completed_stage["structure"]))
            ),
            "relaxed_topology": _package_audit_path(
                package_dir, Path(str(completed_stage["topology"]))
            ),
        }
        write_json(existing_audit_path, migrated)
        return migrated

    out_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(validated_em, em_mdp)
    shutil.copy2(validated_anneal, anneal_mdp)
    base_audit = {
        "created_at": utc_timestamp(),
        "phase": (
            "bulk3d_first_relaxation"
            if bulk3d_mode
            else "dry2d_first_dry_relaxation"
        ),
        "geometry_mode": geometry_mode,
        "executed": execute,
        "accepted": False,
        "em_mdp": str(em_mdp),
        "anneal_mdp": str(anneal_mdp),
        "schedule": {
            "dt_ps": 0.001,
            "nsteps": 11000000,
            "total_time_ns": 11.0,
            "annealing_time_ps": [0, 2000, 3000, 5000, 6000, 8000, 9000, 11000],
            "annealing_temp_K": [300, 1500, 1500, 300, 300, 1500, 1500, 300],
        },
        "reference": (
            "dry_2d_crosslink_script first dry relaxation: GROMACS EM, "
            "annealing, atom-wise wrapping before crosslink selection"
        ),
        "runtime_resources": {
            "gromacs_ntmpi": 1,
            "gromacs_ntomp": ntomp,
            "lammps_ranks": lammps_ranks,
            "lammps_threads_per_rank": 1,
        },
    }
    base_audit["uncrosslinked_input_pdb_sha256"] = input_pdb_sha256
    base_audit["target_system_fingerprint"] = expected_target_fingerprint
    input_box_a = list((unlinked_audit or {}).get("box_A", []))
    if len(input_box_a) == 3:
        input_box_nm = [float(value) / 10.0 for value in input_box_a]
        if not bulk3d_mode and target_box_height_nm is None:
            target_box_height_nm = input_box_nm[2]
        base_audit["boundary_contract"] = {
            "pbc": "xyz" if bulk3d_mode else "xy",
            "box_nm": input_box_nm,
            "box_height_nm": target_box_height_nm if not bulk3d_mode else None,
            "z_wall_planes_nm": (
                None if bulk3d_mode else [0.0, target_box_height_nm]
            ),
            "fixed_z_box_policy_version": (
                None if bulk3d_mode else FIXED_Z_BOX_POLICY_VERSION
            ),
            "wall_position_source": (
                None if bulk3d_mode else "GRO z box boundaries"
            ),
            **(
                {"pressure_coupling": "isotropic C-rescale"}
                if bulk3d_mode
                else {}
            ),
        }
    if not execute:
        audit = {
            **base_audit,
            "relaxation_level": "debug_plan_only",
            "reason_not_executed": "First dry relaxation execution flag was not enabled.",
            "caveat": (
                "The MDP files were written for audit/review only. Because no "
                "uncrosslinked dry EM/anneal was executed, this gate must not "
                "be counted as passed."
            ),
        }
        write_json(package_dir / "first_dry_relaxation_audit.json", audit)
        return audit

    if not unlinked_audit or not unlinked_audit.get("accepted"):
        audit = {
            **base_audit,
            "relaxation_level": "blocked_before_execution",
            "blocked": True,
            "blocker": "uncrosslinked_dry_build_audit is missing or not accepted.",
        }
        write_json(package_dir / "first_dry_relaxation_audit.json", audit)
        return audit

    if input_pdb is None or input_pdb_sha256 is None:
        raise FileNotFoundError("Accepted uncrosslinked build does not provide an existing PDB")

    ff_dir = _single_forcefield_dir(package_dir)

    input_hash_path = out_dir / "uncrosslinked_input_pdb.sha256"
    stored_input_hash = (
        input_hash_path.read_text(encoding="utf-8").strip()
        if input_hash_path.is_file()
        else ""
    )
    substantive_existing_outputs = any(
        any(out_dir.glob(pattern))
        for pattern in ("*.gro", "*.tpr", "*.cpt", "topol.top", "*.edr", "*.trr")
    )
    stale_stage_archive: str | None = None
    existing_stage_audit_path = package_dir / "first_dry_relaxation_audit.json"
    existing_stage_audit = (
        read_json(existing_stage_audit_path)
        if existing_stage_audit_path.is_file()
        else {}
    )
    stale_fixed_z_policy = bool(
        not bulk3d_mode
        and substantive_existing_outputs
        and existing_stage_audit.get("boundary_contract", {}).get(
            "fixed_z_box_policy_version"
        )
        != FIXED_Z_BOX_POLICY_VERSION
    )
    if substantive_existing_outputs and (
        stored_input_hash != input_pdb_sha256 or stale_fixed_z_policy
    ):
        archive_root = package_dir / "stale_stage_archive"
        archive_root.mkdir(parents=True, exist_ok=True)
        label = stored_input_hash[:12] if stored_input_hash else "untracked_input"
        archive_dir = archive_root / f"first_dry_relaxation_{label}"
        suffix = 1
        while archive_dir.exists():
            archive_dir = archive_root / f"first_dry_relaxation_{label}_{suffix}"
            suffix += 1
        shutil.move(str(out_dir), str(archive_dir))
        stale_stage_archive = str(archive_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy2(validated_em, em_mdp)
        shutil.copy2(validated_anneal, anneal_mdp)
    input_hash_path.write_text(input_pdb_sha256 + "\n", encoding="utf-8")
    base_audit["stale_stage_archive"] = stale_stage_archive

    anneal_cpt = out_dir / "first_dry_annealing_11ns.cpt"
    anneal_hash_path = out_dir / "first_dry_annealing_11ns_mdp.sha256"
    effective_installation_path = (
        out_dir / "uncrosslinked_effective_parameter_installation.json"
    )
    current_anneal_hash = _sha256(anneal_mdp)
    current_anneal_semantic_hash = mdp_semantic_sha256(anneal_mdp)
    stored_anneal_hash = (
        anneal_hash_path.read_text(encoding="utf-8").strip()
        if anneal_hash_path.is_file()
        else ""
    )
    anneal_restart_provenance_path = (
        out_dir / "first_dry_annealing_11ns_restart_provenance.json"
    )
    anneal_restart_provenance = (
        read_json(anneal_restart_provenance_path)
        if anneal_restart_provenance_path.is_file()
        else {}
    )
    anneal_mdp_compatible = bool(
        stored_anneal_hash == current_anneal_hash
        or (
            anneal_restart_provenance.get("mdp_semantic_sha256")
            and anneal_restart_provenance.get("mdp_semantic_sha256")
            == current_anneal_semantic_hash
        )
    )
    checkpoint_time_ps = (
        _gmx_checkpoint_time_ps(gmx_executable, anneal_cpt, out_dir)
        if anneal_cpt.is_file()
        else None
    )
    reusable_em = _reuse_converged_em_output(out_dir, deffnm="first_dry_em")
    reusable_effective_installation = (
        read_json(effective_installation_path)
        if effective_installation_path.is_file()
        else {}
    )
    wall_atomtype_overlay: dict[str, Any] = {
        "accepted": False,
        "applied": False,
        "reason": "topology_not_available",
    }
    if (out_dir / "topol.top").is_file() and not bulk3d_mode:
        wall_atomtype_overlay = _ensure_wall_atomtype_overlay(
            out_dir / "topol.top", ff_dir
        )
    precleanup_resume_audit: dict[str, Any] = {}
    precleanup_resume_ready = initial_cleanup_contract is None
    if initial_cleanup_contract is not None:
        precleanup_path = (
            package_dir
            / "cleanup_profiles"
            / f"pre_anneal_{initial_cleanup_contract.profile.value}"
            / "cleanup_profile_audit.json"
        )
        if precleanup_path.is_file() and (out_dir / "uncrosslinked_pdb2gmx.gro").is_file():
            precleanup_resume_audit = read_json(precleanup_path)
            precleanup_resume_ready = bool(
                precleanup_resume_audit.get("accepted")
                and precleanup_resume_audit.get("source_gro_sha256")
                == _sha256(out_dir / "uncrosslinked_pdb2gmx.gro")
                and (
                    bulk3d_mode
                    or precleanup_resume_audit.get("boundary_contract", {}).get(
                        "fixed_z_box_policy_version"
                    )
                    == FIXED_Z_BOX_POLICY_VERSION
                )
            )
    can_resume_anneal = bool(
        anneal_cpt.is_file()
        and checkpoint_time_ps is not None
        and checkpoint_time_ps > 0.0
        and anneal_mdp_compatible
        and reusable_em is not None
        and (out_dir / "topol.top").is_file()
        and reusable_effective_installation.get("accepted")
        and precleanup_resume_ready
    )
    if can_resume_anneal:
        ligpargen_topology_gate = _run_academic_opls_topology_gate(
            package_dir, out_dir
        )
        anneal = _run_formal_annealing_segmented(
            out_dir,
            gmx_executable=gmx_executable,
            mdp="first_dry_annealing_11ns.mdp",
            coordinates="first_dry_em.gro",
            topology="topol.top",
            deffnm="first_dry_annealing_11ns",
            ntomp=ntomp,
            request_gpu=request_gpu,
            maxwarn=2,
        )
        post_em = (
            _run_gmx_grompp_mdrun(
                out_dir,
                gmx_executable=gmx_executable,
                mdp="first_dry_em.mdp",
                coordinates="first_dry_annealing_11ns.gro",
                topology="topol.top",
                deffnm="first_dry_post_em",
                ntomp=ntomp,
                request_gpu=request_gpu,
                maxwarn=2,
            )
            if anneal.get("success")
            else {"success": False, "skipped": True, "reason": "anneal_failed"}
        )
        accepted = bool(post_em.get("success")) and (
            post_em.get("maximum_force") is None
            or float(post_em["maximum_force"]) < 500.0
        )
        audit = {
            **base_audit,
            "relaxation_level": "gromacs_uncrosslinked_em_formal_11ns_anneal_post_em",
            "accepted": accepted,
            "checkpoint_resume": {
                "used": True,
                "checkpoint": str(anneal_cpt),
                "checkpoint_time_ps_before_resume": checkpoint_time_ps,
                "annealing_mdp_sha256": current_anneal_hash,
                "preserved_pdb2gmx_topology": str(out_dir / "topol.top"),
                "preserved_effective_parameter_installation": str(
                    effective_installation_path
                ),
            },
            "input_pdb": str(
                _resolve_package_audit_path(package_dir, unlinked_audit["pdb"])
            ),
            "workdir": str(out_dir),
            "forcefield": str(_single_forcefield_dir(package_dir)),
            "pdb2gmx": {
                "returncode": 0,
                "reused_existing_completed_stage": True,
                "topology": str(out_dir / "topol.top"),
            },
            "effective_central_bond_parameter_installation": (
                reusable_effective_installation
            ),
            "wall_atomtype_overlay": wall_atomtype_overlay,
            "pre_annealing_packed_source_cleanup": precleanup_resume_audit,
            "academic_opls_explicit_topology_gate": ligpargen_topology_gate,
            "em": reusable_em,
            "anneal": anneal,
            "post_em": post_em,
            "relaxed_structure": _package_audit_path(
                package_dir, out_dir / "first_dry_post_em.gro"
            ),
            "relaxed_topology": _package_audit_path(
                package_dir, out_dir / "topol.top"
            ),
            "caveat": (
                "The selector consumes first_dry_post_em.gro, generated only after "
                "the formal 11 ns anneal and post-annealing EM pass."
            ),
        }
        write_json(package_dir / "first_dry_relaxation_audit.json", audit)
        if accepted:
            completed_validation = evaluate_completed_first_dry(
                package_dir,
                input_pdb=input_pdb,
                expected_em_mdp=validated_em,
                expected_anneal_mdp=validated_anneal,
                geometry_mode=geometry_mode,
                target_box_height_nm=target_box_height_nm,
                expected_target_fingerprint=expected_target_fingerprint,
            )
            audit["resume_semantics"] = completed_validation["resume_semantics"]
            audit["resume_status"] = "valid"
            write_json(package_dir / "first_dry_relaxation_audit.json", audit)
        return audit

    ff_name = ff_dir.name.removesuffix(".ff")
    _ensure_workdir_forcefield_alias(out_dir, ff_dir)
    env = os.environ.copy()
    env["GMXLIB"] = str((package_dir / "generated_forcefield").resolve())
    pdb2gmx_cmd = [
        gmx_executable,
        "pdb2gmx",
        "-f",
        str(input_pdb),
        "-o",
        "uncrosslinked_pdb2gmx.gro",
        "-p",
        "topol.top",
        "-ff",
        ff_name,
        "-water",
        "none",
    ]
    pdb2gmx_rc = _run_logged(pdb2gmx_cmd, out_dir, out_dir / "pdb2gmx.log", env=env)
    linear_nitrile_filter: dict[str, Any] = {
        "applied": False,
        "reason": "not_boss_direct_or_pdb2gmx_failed",
    }
    normalized_input_path = package_dir / "normalized_chemical_input.json"
    if (
        pdb2gmx_rc == 0
        and normalized_input_path.is_file()
        and read_json(normalized_input_path).get("force_field_backend") == "boss-direct"
    ):
        linear_nitrile_filter = suppress_boss_linear_nitrile_dihedrals(
            [out_dir / "topol.top", *sorted(out_dir.glob("topol_*.itp"))],
            out_dir / "boss_linear_nitrile_torsion_audit.json",
        )
        linear_nitrile_filter["applied"] = True
    if pdb2gmx_rc == 0 and (out_dir / "uncrosslinked_pdb2gmx.gro").is_file():
        _set_gro_box_from_audit(out_dir / "uncrosslinked_pdb2gmx.gro", unlinked_audit["box_A"])
    if (
        pdb2gmx_rc == 0
        and (out_dir / "topol.top").is_file()
        and not bulk3d_mode
    ):
        wall_atomtype_overlay = _ensure_wall_atomtype_overlay(
            out_dir / "topol.top", ff_dir
        )
    elif pdb2gmx_rc == 0 and bulk3d_mode:
        wall_atomtype_overlay = {
            "accepted": True,
            "applied": False,
            "reason": "periodic_3d_bulk_has_no_walls",
        }

    ligpargen_topology_gate: dict[str, Any] = {
        "accepted": False,
        "applied": False,
        "reason": "pdb2gmx_failed",
    }
    if pdb2gmx_rc == 0:
        ligpargen_topology_gate = _run_academic_opls_topology_gate(
            package_dir, out_dir
        )

    effective_installation: dict[str, Any] = {
        "accepted": False,
        "applied": False,
        "reason": "pdb2gmx_failed",
    }
    effective_spec = package_dir / "generated_forcefield" / "effective_central_bond_parameters.json"
    if pdb2gmx_rc == 0 and (out_dir / "topol.top").is_file():
        if effective_spec.is_file():
            from .effective_central_bond_topology import install_effective_central_bond_parameters

            empty_insertions = out_dir / "uncrosslinked_empty_special_bond_endpoints.csv"
            empty_insertions.write_text(
                "polymer_atom_serial,linker_atom_serial\n", encoding="utf-8"
            )
            top_text = (out_dir / "topol.top").read_text(encoding="utf-8", errors="ignore")
            local_itps = [
                out_dir / match
                for match in re.findall(r'^\s*#include\s+"(topol_[^"]+\.itp)"', top_text, re.MULTILINE)
            ]
            installation_targets = local_itps or [out_dir / "topol.top"]
            per_file = []
            for index, target_topology in enumerate(installation_targets):
                per_file.append(
                    install_effective_central_bond_parameters(
                        target_topology,
                        ff_dir / "ffnonbonded.itp",
                        empty_insertions,
                        effective_spec,
                        out_dir / f"uncrosslinked_effective_parameter_installation_{index:02d}.json",
                        allow_empty_endpoints=True,
                    )
                )
            effective_installation = {
                "created_at": utc_timestamp(),
                "phase": "uncrosslinked_split_topology_effective_parameter_installation",
                "applied": any(row.get("applied", True) for row in per_file),
                "not_applicable": bool(per_file)
                and all(row.get("not_applicable", False) for row in per_file),
                "accepted": bool(per_file) and all(row.get("accepted") for row in per_file),
                "target_count": len(per_file),
                "targets": [row.get("topology") for row in per_file],
                "added_periodic_proper_count": sum(
                    int(row.get("added_periodic_proper_count", 0)) for row in per_file
                ),
                "removed_proper_count": sum(
                    int(row.get("removed_proper_count", 0)) for row in per_file
                ),
                "per_file_audits": [
                    str(out_dir / f"uncrosslinked_effective_parameter_installation_{index:02d}.json")
                    for index in range(len(per_file))
                ],
            }
            if effective_installation["not_applicable"]:
                effective_installation["reason"] = (
                    "junction_local_models_not_applicable_to_uncrosslinked_topologies"
                )
        else:
            effective_installation = {
                "created_at": utc_timestamp(),
                "phase": "uncrosslinked_split_topology_effective_parameter_installation",
                "applied": False,
                "accepted": True,
                "target_count": 0,
                "targets": [],
                "added_periodic_proper_count": 0,
                "removed_proper_count": 0,
                "per_file_audits": [],
                "reason": "package_has_no_effective_central_bond_parameter_spec",
            }
        write_json(effective_installation_path, effective_installation)

    em = {"success": False, "skipped": True, "reason": "pdb2gmx_failed"}
    anneal = {"success": False, "skipped": True, "reason": "em_failed"}
    post_em = {"success": False, "skipped": True, "reason": "anneal_failed"}
    initial_cleanup: dict[str, Any] = {
        "executed": False,
        "accepted": initial_cleanup_contract is None,
        "required": initial_cleanup_contract is not None,
        "reason_not_executed": "Pre-annealing packed-source cleanup was not requested.",
    }
    em_coordinates = "uncrosslinked_pdb2gmx.gro"
    if (
        pdb2gmx_rc == 0
        and (out_dir / "topol.top").is_file()
        and ligpargen_topology_gate.get("accepted")
        and effective_installation.get("accepted")
        and initial_cleanup_contract is not None
    ):
        initial_cleanup = run_cleanup_profile(
            package_dir,
            source_gro=out_dir / "uncrosslinked_pdb2gmx.gro",
            source_topology=out_dir / "topol.top",
            system=cleanup_system,
            contract=initial_cleanup_contract,
            gmx_executable=gmx_executable,
            jobs=cleanup_jobs,
            ntomp=ntomp,
            request_gpu=request_gpu,
            lammps_command=lammps_command,
            lammps_cpu_command=lammps_cpu_command,
            mpiexec_command=mpiexec_command,
            lammps_acceleration=lammps_acceleration,
            lammps_gpu_id=lammps_gpu_id,
            lammps_gpu_architecture=lammps_gpu_architecture,
            lammps_ranks=lammps_ranks,
            lammps_gpu_ranks=lammps_gpu_ranks,
            lammps_kokkos_threads=lammps_kokkos_threads,
            stage_label=f"pre_anneal_{initial_cleanup_contract.profile.value}",
            pbc_dimensions="xyz" if bulk3d_mode else "xy",
            target_box_height_nm=(
                None if bulk3d_mode else target_box_height_nm
            ),
        )
        if initial_cleanup.get("accepted"):
            em_coordinates = str(initial_cleanup["final_structure"])
    if (
        pdb2gmx_rc == 0
        and (out_dir / "topol.top").is_file()
        and ligpargen_topology_gate.get("accepted")
        and effective_installation.get("accepted")
        and initial_cleanup.get("accepted")
    ):
        em = _run_gmx_grompp_mdrun(
            out_dir,
            gmx_executable=gmx_executable,
            mdp="first_dry_em.mdp",
            coordinates=em_coordinates,
            topology="topol.top",
            deffnm="first_dry_em",
            ntomp=ntomp,
            request_gpu=request_gpu,
            maxwarn=2,
        )
    if em.get("success"):
        anneal = _run_formal_annealing_segmented(
            out_dir,
            gmx_executable=gmx_executable,
            mdp="first_dry_annealing_11ns.mdp",
            coordinates="first_dry_em.gro",
            topology="topol.top",
            deffnm="first_dry_annealing_11ns",
            ntomp=ntomp,
            request_gpu=request_gpu,
            maxwarn=2,
        )
    if anneal.get("success"):
        post_em = _run_gmx_grompp_mdrun(
            out_dir,
            gmx_executable=gmx_executable,
            mdp="first_dry_em.mdp",
            coordinates="first_dry_annealing_11ns.gro",
            topology="topol.top",
            deffnm="first_dry_post_em",
            ntomp=ntomp,
            request_gpu=request_gpu,
            maxwarn=2,
        )

    accepted = bool(post_em.get("success")) and (
        post_em.get("maximum_force") is None or float(post_em["maximum_force"]) < 500.0
    )
    audit = {
        **base_audit,
        "relaxation_level": "gromacs_uncrosslinked_em_formal_11ns_anneal_post_em",
        "accepted": accepted,
        "input_pdb": str(input_pdb),
        "workdir": str(out_dir),
        "forcefield": str(ff_dir),
        "pdb2gmx": {
            "command": pdb2gmx_cmd,
            "returncode": pdb2gmx_rc,
            "log": str(out_dir / "pdb2gmx.log"),
        },
        "academic_opls_explicit_topology_gate": ligpargen_topology_gate,
        "boss_linear_nitrile_torsion_filter": linear_nitrile_filter,
        "effective_central_bond_parameter_installation": effective_installation,
        "wall_atomtype_overlay": wall_atomtype_overlay,
        "pre_annealing_packed_source_cleanup": initial_cleanup,
        "em": em,
        "anneal": anneal,
        "post_em": post_em,
        "relaxed_structure": _package_audit_path(
            package_dir, out_dir / "first_dry_post_em.gro"
        ),
        "relaxed_topology": _package_audit_path(
            package_dir, out_dir / "topol.top"
        ),
        "caveat": (
            "The selector consumes first_dry_post_em.gro, generated only after "
            "the formal 11 ns anneal and post-annealing EM pass."
        ),
    }
    write_json(package_dir / "first_dry_relaxation_audit.json", audit)
    if accepted:
        completed_validation = evaluate_completed_first_dry(
            package_dir,
            input_pdb=input_pdb,
            expected_em_mdp=validated_em,
            expected_anneal_mdp=validated_anneal,
            geometry_mode=geometry_mode,
            target_box_height_nm=target_box_height_nm,
            expected_target_fingerprint=expected_target_fingerprint,
        )
        audit["resume_semantics"] = completed_validation["resume_semantics"]
        audit["resume_status"] = "valid"
        write_json(package_dir / "first_dry_relaxation_audit.json", audit)
    return audit


def _run_logged(
    command: list[str],
    cwd: Path,
    log_path: Path,
    *,
    env: dict[str, str] | None = None,
) -> int:
    with log_path.open("w", encoding="utf-8") as handle:
        completed = subprocess.run(
            command,
            cwd=cwd,
            env=env,
            text=True,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    return completed.returncode


def _single_forcefield_dir(package_dir: Path) -> Path:
    ff_dirs = _forcefield_dirs(package_dir / "generated_forcefield")
    if len(ff_dirs) != 1:
        raise ValueError(f"Expected exactly one generated force field, found {ff_dirs}")
    return ff_dirs[0]


def _raw_build_paths(
    raw_audit: dict[str, Any], package_dir: Path
) -> tuple[Path, Path, Path]:
    recorded_pdb = Path(raw_audit["raw_pdb"])
    recorded_insertion = Path(raw_audit["crosslink_insertion_map"])
    local_raw_dir = package_dir.resolve() / recorded_pdb.parent.name
    local_pdb = local_raw_dir / recorded_pdb.name
    local_insertion = local_raw_dir / recorded_insertion.name
    if local_pdb.is_file() and local_insertion.is_file():
        raw_dir = local_raw_dir
        raw_pdb = local_pdb
        insertion_csv = local_insertion
    else:
        raw_pdb = recorded_pdb.resolve()
        raw_dir = raw_pdb.parent
        insertion_csv = recorded_insertion.resolve()
    if not raw_dir.is_relative_to(package_dir.resolve()):
        raise ValueError(
            "Raw-build audit resolves outside the active package. Copy or regenerate "
            f"the raw artifacts under {package_dir} before running topology gates: {raw_dir}"
        )
    return raw_dir, raw_pdb, insertion_csv


def _parse_pdb_box_a(lines: list[str]) -> np.ndarray | None:
    for line in lines:
        if not line.startswith("CRYST1"):
            continue
        try:
            return np.array(
                [
                    float(line[6:15]),
                    float(line[15:24]),
                    float(line[24:33]),
                ],
                dtype=float,
            )
        except Exception:
            return None
    return None


def _reimage_crosslink_endpoints_for_pdb2gmx(
    raw_pdb: Path,
    insertion_csv: Path,
    out_pdb: Path,
    *,
    pbc_dimensions: str = "xy",
) -> dict[str, Any]:
    """Create a pdb2gmx-facing PDB whose specbond endpoints are direct neighbors.

    The crosslink selector is allowed to use xy minimum-image distances for a
    2D membrane.  pdb2gmx, however, matches specbond records from direct input
    coordinates.  This mirrors the historical dry-builder repair: only the
    linker endpoint atoms listed in the insertion map are shifted by periodic
    images so they sit next to their intended polymer target atoms.
    """
    lines = raw_pdb.read_text(encoding="utf-8", errors="replace").splitlines(True)
    box_a = _parse_pdb_box_a(lines)
    if box_a is None or np.any(box_a <= 0.0):
        audit = {
            "created_at": utc_timestamp(),
            "phase": "pdb2gmx_endpoint_reimage",
            "success": False,
            "raw_pdb": str(raw_pdb),
            "out_pdb": str(out_pdb),
            "blocker": "raw PDB has no valid CRYST1 box.",
        }
        write_json(raw_pdb.parent / "pdb2gmx_reimage_audit.json", audit)
        return audit

    atom_line_by_serial: dict[int, int] = {}
    coord_by_serial: dict[int, np.ndarray] = {}
    for index, line in enumerate(lines):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        try:
            serial = int(line[6:11])
            xyz = np.array(
                [
                    float(line[30:38]),
                    float(line[38:46]),
                    float(line[46:54]),
                ],
                dtype=float,
            )
        except Exception:
            continue
        atom_line_by_serial[serial] = index
        coord_by_serial[serial] = xyz

    moved_rows: list[dict[str, Any]] = []
    for row in read_csv_rows(insertion_csv):
        try:
            endpoint_serial = int(row["linker_atom_serial"])
            target_serial = int(row["polymer_atom_serial"])
        except Exception:
            continue
        if (
            endpoint_serial not in coord_by_serial
            or target_serial not in coord_by_serial
            or endpoint_serial not in atom_line_by_serial
        ):
            moved_rows.append(
                {
                    "link_id": row.get("link_id", ""),
                    "side": row.get("side", ""),
                    "endpoint_serial": endpoint_serial,
                    "target_serial": target_serial,
                    "moved": False,
                    "reason": "endpoint_or_target_missing",
                }
            )
            continue
        old_xyz = coord_by_serial[endpoint_serial]
        target_xyz = coord_by_serial[target_serial]
        delta = old_xyz - target_xyz
        delta_mic = delta.copy()
        for axis in tuple("xyz".index(token) for token in pbc_dimensions):
            length = float(box_a[axis])
            if length > 1.0e-12:
                delta_mic[axis] = delta_mic[axis] - round(delta_mic[axis] / length) * length
        new_xyz = target_xyz + delta_mic
        line_index = atom_line_by_serial[endpoint_serial]
        old_line = lines[line_index].rstrip("\n")
        lines[line_index] = (
            f"{old_line[:30]}{new_xyz[0]:8.3f}{new_xyz[1]:8.3f}{new_xyz[2]:8.3f}"
            f"{old_line[54:]}\n"
        )
        coord_by_serial[endpoint_serial] = new_xyz
        moved_rows.append(
            {
                "link_id": row.get("link_id", ""),
                "side": row.get("side", ""),
                "endpoint_serial": endpoint_serial,
                "target_serial": target_serial,
                "moved": True,
                "old_direct_distance_A": round(float(np.linalg.norm(old_xyz - target_xyz)), 6),
                "new_direct_distance_A": round(float(np.linalg.norm(new_xyz - target_xyz)), 6),
                "image_shift_A": " ".join(
                    f"{value:.6f}" for value in (new_xyz - old_xyz)
                ),
            }
        )

    out_pdb.write_text("".join(lines), encoding="utf-8")
    write_csv_rows(raw_pdb.parent / "pdb2gmx_reimage_endpoint_moves.csv", moved_rows)
    moved_count = sum(1 for row in moved_rows if row.get("moved"))
    max_new_distance = max(
        (float(row["new_direct_distance_A"]) for row in moved_rows if row.get("moved")),
        default=float("inf"),
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "pdb2gmx_endpoint_reimage",
        "success": moved_count == len(read_csv_rows(insertion_csv)) and max_new_distance <= 2.0,
        "raw_pdb": str(raw_pdb),
        "out_pdb": str(out_pdb),
        "insertion_csv": str(insertion_csv),
        "box_A": [round(float(value), 6) for value in box_a],
        "pbc_dimensions": pbc_dimensions,
        "endpoint_rows": len(moved_rows),
        "moved_count": moved_count,
        "max_new_direct_distance_A": None
        if not math.isfinite(max_new_distance)
        else round(max_new_distance, 6),
        "moves_csv": str(raw_pdb.parent / "pdb2gmx_reimage_endpoint_moves.csv"),
    }
    write_json(raw_pdb.parent / "pdb2gmx_reimage_audit.json", audit)
    return audit


def _ensure_workdir_forcefield_alias(workdir: Path, ff_dir: Path) -> None:
    alias = workdir / "10Q5.ff"
    if alias.exists() or alias.is_symlink():
        if alias.resolve() == ff_dir.resolve():
            return
        if alias.is_symlink():
            alias.unlink()
        else:
            raise FileExistsError(f"{alias} exists and is not the expected force-field alias")
    alias.symlink_to(ff_dir.resolve(), target_is_directory=True)


def _ensure_wall_atomtype_overlay(topology: Path, ff_dir: Path) -> dict[str, Any]:
    """Compatibility wrapper around the shared GROMACS wall contract."""
    return provision_gromacs_wall_contract(
        topology,
        require_wall=True,
        forcefield_dir=ff_dir,
        audit_path=topology.parent / "gromacs_wall_contract_audit.json",
        stage="dry2d_integrated",
    )


def _write_probe_mdp(path: Path) -> None:
    path.write_text(
        """integrator = steep
emtol = 500
emstep = 0.001
nsteps = 50
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb = 1.0
rvdw = 1.0
pbc = xyz
constraints = none
""",
        encoding="utf-8",
    )


def _write_formal_em_mdp(path: Path) -> None:
    path.write_text(
        """; Formal dry 2D membrane minimization.
integrator              = steep
emtol                   = 500.0
emstep                  = 0.001
nsteps                  = 200000
cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.2
coulombtype             = PME
rcoulomb                = 1.2
vdwtype                 = Cut-off
rvdw                    = 1.2
pbc                     = xy
periodic_molecules      = yes
wall_r_linpot           = 0.2
ewald-geometry          = 3dc
nwall                   = 2
wall-atomtype           = W W
wall-type               = 12-6
constraints             = none
""",
        encoding="utf-8",
    )


def _write_formal_annealing_mdp(path: Path) -> None:
    path.write_text(
        """; -------------- Multi-cycle Annealing MDP for GROMACS ----------------
; Mirrors the post-crosslink dry-membrane annealing block from
; Algorithms_for_building_2D_membrane/make_dry_membrane.sh.
title           = 3-cycle Simulated Annealing between 300K and 1500K

; Run control
integrator            = md
dt                    = 0.001
nsteps                = 11000000

; Output control
nstxout_compressed    = 5000
nstvout               = 0
nstenergy             = 0
nstlog                = 1000

; Neighbor searching & cutoffs
cutoff-scheme         = Verlet
nstlist               = 20
rlist                 = 1.5
rcoulomb              = 1.2
rvdw                  = 1.2
rvdw-switch           = 0.9
vdw-modifier          = Potential-shift-Verlet
DispCorr              = EnerPres

; Electrostatics
coulombtype           = PME

; Temperature coupling
tcoupl                = V-rescale
tc_grps               = System
tau_t                 = 0.5
ref_t                 = 300

; Pressure coupling
pcoupl                = Berendsen
pcoupltype            = semiisotropic
tau_p                 = 10.0
compressibility       = 4.5e-5 0.0
ref_p                 = 100.0 0.0

; Constraints
constraints           = h-bonds
constraint_algorithm  = lincs
lincs_iter            = 1
lincs_order           = 4

; Periodic boundary conditions
pbc                   = xy
wall_r_linpot         = 0.2
ewald-geometry        = 3dc
nwall                 = 2
wall-atomtype         = W  W
wall-type             = 12-6

; Velocity generation
gen_vel               = yes
gen_temp              = 300
gen_seed              = -1

; Multi-cycle annealing
annealing             = single
annealing-npoints     = 8
annealing-time        = 0     2000   3000   5000   6000   8000   9000  11000
annealing-temp        = 300   1500   1500    300    300   1500   1500   300

periodic_molecules    = yes
""",
        encoding="utf-8",
    )


def _center_gro_z(source: Path, target: Path) -> None:
    lines, atom_count, coords, box = _read_gro_coordinates(source)
    if atom_count == 0:
        raise ValueError(f"No atoms in {source}")
    z_center = 0.5 * (float(coords[:, 2].min()) + float(coords[:, 2].max()))
    shift = 0.5 * float(box[2]) - z_center
    body: list[str] = []
    for line in lines[2 : 2 + atom_count]:
        xyz = np.array(
            [float(line[20:28]), float(line[28:36]), float(line[36:44])],
            dtype=float,
        )
        xyz[2] = (xyz[2] + shift) % float(box[2])
        body.append(f"{line[:20]}{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{line[44:]}")
    target.write_text("\n".join([lines[0], str(atom_count), *body, lines[-1]]) + "\n", encoding="utf-8")


def _wrap_gro_xy_for_qc(source: Path, target: Path) -> dict[str, Any]:
    lines, atom_count, _coords, box = _read_gro_coordinates(source)
    if atom_count == 0 or float(box[0]) <= 0.0 or float(box[1]) <= 0.0:
        raise ValueError(f"Invalid GRO coordinates or box for xy wrapping: {source}")
    body: list[str] = []
    wrapped_x = 0
    wrapped_y = 0
    for line in lines[2 : 2 + atom_count]:
        x = float(line[20:28])
        y = float(line[28:36])
        z = float(line[36:44])
        new_x = x % float(box[0])
        new_y = y % float(box[1])
        wrapped_x += int(abs(new_x - x) > 1.0e-12)
        wrapped_y += int(abs(new_y - y) > 1.0e-12)
        body.append(
            f"{line[:20]}{new_x:8.3f}{new_y:8.3f}{z:8.3f}{line[44:]}"
        )
    target.write_text(
        "\n".join([lines[0], str(atom_count), *body, lines[-1]]) + "\n",
        encoding="utf-8",
    )
    return {
        "created_at": utc_timestamp(),
        "phase": "post_annealing_xy_coordinate_wrapping",
        "source": str(source),
        "output": str(target),
        "atom_count": atom_count,
        "box_nm": [float(value) for value in box[:3]],
        "wrapped_x_atom_count": wrapped_x,
        "wrapped_y_atom_count": wrapped_y,
        "z_coordinates_unchanged": True,
        "pbc_dimensions": "xy",
    }


def _parse_maximum_force(log_path: Path) -> float | None:
    if not log_path.is_file():
        return None
    text = log_path.read_text(encoding="utf-8", errors="replace")
    match = re.search(r"Maximum force\s+=\s+([0-9.eE+-]+|inf|-inf)", text, flags=re.IGNORECASE)
    return float(match.group(1)) if match else None


def _reuse_converged_em_output(
    workdir: Path,
    *,
    deffnm: str,
    force_limit: float = 500.0,
) -> dict[str, Any] | None:
    output_gro = workdir / f"{deffnm}.gro"
    if not output_gro.is_file():
        return None
    logs = [workdir / f"{deffnm}.log", *workdir.glob(f"#{deffnm}.log.*#")]
    logs = sorted(
        (path for path in logs if path.is_file()),
        key=lambda path: path.stat().st_mtime,
        reverse=True,
    )
    output_mtime = output_gro.stat().st_mtime
    for log_path in logs:
        text = _read_text_if_exists(log_path)
        maximum_force = _parse_maximum_force(log_path)
        if (
            "converged to Fmax <" not in text
            or maximum_force is None
            or not math.isfinite(maximum_force)
            or maximum_force >= force_limit
        ):
            continue
        if abs(log_path.stat().st_mtime - output_mtime) > 60.0:
            continue
        return {
            "success": True,
            "reused_existing_completed_stage": True,
            "deffnm": deffnm,
            "output_gro": str(output_gro),
            "log": str(log_path),
            "maximum_force": maximum_force,
            "force_limit": force_limit,
            "output_sha256": _sha256(output_gro),
            "log_sha256": _sha256(log_path),
            "reason": (
                "A completed finite-force EM output and its matching converged "
                "GROMACS log were reused during checkpoint recovery."
            ),
        }
    return None


def _read_text_if_exists(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="replace") if path.is_file() else ""


def _mdrun_fatal_health_signals(text: str) -> list[str]:
    patterns = {
        "lincs_warning": r"\bLINCS WARNING\b|Too many LINCS warnings",
        "cuda_fault": r"CUDA error #(?:700|717)\b|cudaErrorIllegalAddress|"
        r"illegal memory access|Freeing of the device buffer failed",
        "fatal_error": r"\bFatal error:",
        "nonfinite_state": r"\b(?:NaN|not finite)\b",
    }
    return [
        name
        for name, pattern in patterns.items()
        if re.search(pattern, text, flags=re.IGNORECASE)
    ]


def _parse_last_mdrun_step(*paths: Path) -> int | None:
    steps: list[int] = []
    for path in paths:
        text = _read_text_if_exists(path)
        if not text:
            continue
        steps.extend(int(value) for value in re.findall(r"\bstep\s+(\d+)\b", text))
    return max(steps) if steps else None


def _checkpoint_record(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {"exists": False}
    stat = path.stat()
    return {
        "exists": True,
        "path": str(path),
        "size": stat.st_size,
        "mtime": stat.st_mtime,
        "mtime_iso": __import__("datetime").datetime.fromtimestamp(stat.st_mtime).isoformat(),
    }


def _gmx_checkpoint_time_ps(gmx_executable: str, checkpoint: Path, workdir: Path) -> float | None:
    if not checkpoint.is_file():
        return None
    completed = subprocess.run(
        [gmx_executable, "check", "-f", str(checkpoint)],
        cwd=workdir,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    match = re.search(
        r"Last frame\s+\S+\s+time\s+([0-9.eE+-]+)",
        completed.stdout,
        flags=re.IGNORECASE,
    )
    return float(match.group(1)) if match else None


def _mdp_target_time_ps(path: Path) -> float | None:
    if not path.is_file():
        return None
    nsteps: int | None = None
    dt_ps: float | None = None
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line or "=" not in line:
            continue
        key, value = [part.strip() for part in line.split("=", 1)]
        if key == "nsteps":
            try:
                nsteps = int(float(value.split()[0]))
            except Exception:
                pass
        elif key == "dt":
            try:
                dt_ps = float(value.split()[0])
            except Exception:
                pass
    if nsteps is None or dt_ps is None:
        return None
    return nsteps * dt_ps


def _checkpoint_to_gro(
    gmx_executable: str,
    workdir: Path,
    *,
    deffnm: str,
    output_gro: str,
) -> dict[str, Any]:
    command = [
        gmx_executable,
        "trjconv",
        "-s",
        f"{deffnm}.tpr",
        "-f",
        f"{deffnm}.cpt",
        "-o",
        output_gro,
    ]
    stdout_path = workdir / f"{deffnm}_checkpoint_to_gro.stdout"
    with stdout_path.open("w", encoding="utf-8") as handle:
        completed = subprocess.run(
            command,
            cwd=workdir,
            env=os.environ.copy(),
            input="0\n",
            text=True,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    return {
        "command": command,
        "returncode": completed.returncode,
        "stdout_log": str(stdout_path),
        "output_gro": str(workdir / output_gro),
        "output_exists": (workdir / output_gro).is_file(),
    }


def _latest_matching_file(paths: list[Path]) -> Path | None:
    existing = [path for path in paths if path.is_file()]
    if not existing:
        return None
    return max(existing, key=lambda path: path.stat().st_mtime)


def _run_formal_annealing_segmented(
    workdir: Path,
    *,
    gmx_executable: str,
    mdp: str,
    coordinates: str,
    topology: str,
    deffnm: str,
    ntomp: int,
    request_gpu: bool,
    maxwarn: int = 1,
    max_segments: int = 1000,
    maxh_per_segment: float = 0.03,
    no_progress_limit: int = 3,
    max_rewind_attempts: int = 3,
    state_checkpoint: str | None = None,
) -> dict[str, Any]:
    """Run long formal annealing as restartable checkpoint-driven segments."""

    env = os.environ.copy()
    wall_contract = preflight_gromacs_wall_contract(
        workdir / topology,
        workdir / mdp,
        audit_path=workdir / f"{deffnm}_gromacs_wall_preflight.json",
        stage=deffnm,
    )
    grompp_cmd = [
        gmx_executable,
        "grompp",
        "-f",
        mdp,
        "-c",
        coordinates,
        "-p",
        topology,
        "-o",
        f"{deffnm}.tpr",
        "-maxwarn",
        str(maxwarn),
    ]
    if state_checkpoint:
        grompp_cmd.extend(["-t", state_checkpoint])
    grompp_log = workdir / f"{deffnm}_grompp.log"
    grompp_rc = _run_logged(grompp_cmd, workdir, grompp_log, env=env)
    segment_audit_path = workdir / f"{deffnm}_segmented_audit.json"
    segment_records: list[dict[str, Any]] = []
    final_stdout_path = workdir / f"{deffnm}_segmented_mdrun.stdout"
    final_rc = -1
    no_progress_count = 0
    cpt = workdir / f"{deffnm}.cpt"
    prev_cpt = workdir / f"{deffnm}_prev.cpt"
    mdp_path = workdir / mdp
    mdp_hash_path = workdir / f"{deffnm}_mdp.sha256"
    current_mdp_hash = _sha256(mdp_path) if mdp_path.is_file() else ""
    provenance_path = workdir / f"{deffnm}_restart_provenance.json"
    coordinate_path = workdir / coordinates
    topology_path = workdir / topology
    state_checkpoint_path = workdir / state_checkpoint if state_checkpoint else None
    current_provenance = {
        "mdp": str(mdp_path),
        "mdp_sha256": current_mdp_hash,
        "mdp_semantic_sha256": mdp_semantic_sha256(mdp_path),
        "coordinates": str(coordinate_path),
        "coordinates_sha256": _sha256(coordinate_path)
        if coordinate_path.is_file()
        else "",
        "topology": str(topology_path),
        "topology_sha256": _sha256(topology_path) if topology_path.is_file() else "",
        "topology_semantic_sha256": topology_semantic_sha256(topology_path),
        "state_checkpoint": str(state_checkpoint_path) if state_checkpoint_path else "",
        "state_checkpoint_sha256": (
            _sha256(state_checkpoint_path)
            if state_checkpoint_path is not None and state_checkpoint_path.is_file()
            else ""
        ),
    }
    previous_provenance = (
        read_json(provenance_path) if provenance_path.is_file() else {}
    )
    coordinates_match = bool(previous_provenance) and (
        previous_provenance.get("coordinates_sha256")
        == current_provenance.get("coordinates_sha256")
    )
    state_checkpoint_matches = bool(
        not state_checkpoint
        or previous_provenance.get("state_checkpoint_sha256")
        == current_provenance.get("state_checkpoint_sha256")
    )
    mdp_exact = bool(previous_provenance) and (
        previous_provenance.get("mdp_sha256")
        == current_provenance.get("mdp_sha256")
    )
    topology_exact = bool(previous_provenance) and (
        previous_provenance.get("topology_sha256")
        == current_provenance.get("topology_sha256")
    )
    mdp_semantic = bool(
        previous_provenance.get("mdp_semantic_sha256")
        and previous_provenance.get("mdp_semantic_sha256")
        == current_provenance.get("mdp_semantic_sha256")
    )
    topology_semantic = bool(
        previous_provenance.get("topology_semantic_sha256")
        and previous_provenance.get("topology_semantic_sha256")
        == current_provenance.get("topology_semantic_sha256")
    )
    provenance_matches = bool(
        previous_provenance
        and coordinates_match
        and state_checkpoint_matches
        and (mdp_exact or mdp_semantic)
        and (topology_exact or topology_semantic)
    )
    provenance_compatibility_mode = (
        "byte_exact"
        if provenance_matches and mdp_exact and topology_exact
        else "semantic_migration"
        if provenance_matches
        else "incompatible"
    )
    if provenance_matches and segment_audit_path.is_file():
        existing_payload = read_json(segment_audit_path)
        existing_records = existing_payload.get("segments", [])
        if isinstance(existing_records, list):
            segment_records = [
                record for record in existing_records if isinstance(record, dict)
            ]
    prior_fatal_health_signals = sorted(
        {
            signal
            for record in segment_records
            if isinstance(record.get("segment"), int)
            for signal in (
                record.get("fatal_health_signals")
                or _mdrun_fatal_health_signals(
                    _read_text_if_exists(
                        workdir / f"{deffnm}_segment{record['segment']:04d}_mdrun.stdout"
                    )
                )
            )
        }
    )
    phase_duration_ps = _mdp_target_time_ps(mdp_path)
    input_checkpoint_time_ps = (
        _gmx_checkpoint_time_ps(gmx_executable, state_checkpoint_path, workdir)
        if state_checkpoint_path is not None and state_checkpoint_path.is_file()
        else None
    )
    # grompp imports coordinates, velocities, and coupling state from ``-t``,
    # but a newly generated phase TPR starts its own clock at zero unless the
    # MDP explicitly changes tinit/init-step.  Checkpoint time is therefore
    # provenance, not an offset to the phase completion target.
    target_time_ps = phase_duration_ps
    checkpoint_to_gro: dict[str, Any] | None = None
    if cpt.is_file() and not provenance_matches:
        segment_records = []
        stamp = utc_timestamp().replace(":", "").replace("-", "")
        decision_path = workdir / f"{deffnm}_restart_decision.json"
        write_json(
            decision_path,
            {
                "created_at": utc_timestamp(),
                "accepted": True,
                "decision": "archive_incompatible_checkpoint_before_restart",
                "previous_provenance": previous_provenance,
                "current_provenance": current_provenance,
                "checks": {
                    "coordinates_byte_identical": coordinates_match,
                    "state_checkpoint_byte_identical": state_checkpoint_matches,
                    "mdp_byte_identical": mdp_exact,
                    "mdp_semantically_equivalent": mdp_semantic,
                    "topology_byte_identical": topology_exact,
                    "topology_semantically_equivalent": topology_semantic,
                },
                "mutation_authorized": True,
            },
        )
        archived: list[str] = []
        for stale_path in (
            cpt,
            prev_cpt,
            workdir / f"{deffnm}.gro",
            segment_audit_path,
        ):
            if stale_path.is_file():
                backup = workdir / f"{stale_path.name}.stale_provenance_{stamp}"
                shutil.move(str(stale_path), str(backup))
                archived.append(str(backup))
        write_json(
            workdir / f"{deffnm}_stale_checkpoint_audit.json",
            {
                "created_at": utc_timestamp(),
                "reason": "annealing_restart_provenance_changed",
                "previous_provenance": previous_provenance,
                "current_provenance": current_provenance,
                "restart_decision_audit": str(decision_path),
                "archived_files": archived,
                "action": (
                    "stale checkpoint, terminal coordinates, and segment audit were "
                    "moved aside before starting a new annealing trajectory"
                ),
            },
        )
    mdp_hash_path.write_text(current_mdp_hash + "\n", encoding="utf-8")
    write_json(provenance_path, current_provenance)
    last_checkpoint_time_ps = _gmx_checkpoint_time_ps(gmx_executable, cpt, workdir) or 0.0
    rewind_attempts = 0
    completed_segment_numbers = [
        int(record["segment"])
        for record in segment_records
        if isinstance(record.get("segment"), int)
    ]
    first_segment_number = max(completed_segment_numbers, default=0) + 1

    fatal_health_signals = list(prior_fatal_health_signals)
    if grompp_rc == 0 and not fatal_health_signals:
        for segment in range(
            first_segment_number,
            first_segment_number + max_segments,
        ):
            if (workdir / f"{deffnm}.gro").is_file():
                final_rc = 0
                break
            if (
                target_time_ps is not None
                and last_checkpoint_time_ps >= target_time_ps - 1.0e-3
                and cpt.is_file()
            ):
                checkpoint_to_gro = _checkpoint_to_gro(
                    gmx_executable,
                    workdir,
                    deffnm=deffnm,
                    output_gro=f"{deffnm}.gro",
                )
                segment_records.append(
                    {
                        "segment": segment,
                        "recovery_action": "checkpoint_to_gro_at_target_time",
                        "target_time_ps": target_time_ps,
                        "last_checkpoint_time_ps": last_checkpoint_time_ps,
                        "checkpoint_to_gro": checkpoint_to_gro,
                    }
                )
                write_json(segment_audit_path, {"segments": segment_records})
                if checkpoint_to_gro.get("returncode") == 0 and checkpoint_to_gro.get("output_exists"):
                    final_rc = 0
                    break
            before_cpt = _checkpoint_record(cpt)
            before_time_ps = _gmx_checkpoint_time_ps(gmx_executable, cpt, workdir)
            command = [
                gmx_executable,
                "mdrun",
                "-ntmpi",
                "1",
                "-ntomp",
                str(ntomp),
                "-deffnm",
                deffnm,
                "-v",
                "-cpt",
                "0.5",
                "-noappend",
                "-maxh",
                f"{maxh_per_segment:g}",
            ]
            if request_gpu:
                command.extend(["-nb", "gpu", "-pme", "gpu", "-bonded", "gpu", "-gpu_id", "0"])
            if cpt.is_file():
                command.extend(["-cpi", f"{deffnm}.cpt"])
            stdout_path = workdir / f"{deffnm}_segment{segment:04d}_mdrun.stdout"
            rc = _run_logged(command, workdir, stdout_path, env=env)
            segment_health_signals = _mdrun_fatal_health_signals(
                _read_text_if_exists(stdout_path)
            )
            after_cpt = _checkpoint_record(cpt)
            after_time_ps = _gmx_checkpoint_time_ps(gmx_executable, cpt, workdir)
            after_step = _parse_last_mdrun_step(stdout_path)
            advanced = bool(
                (
                    after_time_ps is not None
                    and before_time_ps is not None
                    and after_time_ps > before_time_ps + 1.0e-6
                )
                or (
                    after_time_ps is not None
                    and after_time_ps > last_checkpoint_time_ps + 1.0e-6
                )
                or (
                    before_cpt.get("exists")
                    and after_cpt.get("exists")
                    and after_cpt.get("mtime", 0.0) > before_cpt.get("mtime", 0.0)
                    and after_cpt.get("size", 0) > 0
                )
                or (not before_cpt.get("exists") and after_cpt.get("exists"))
            )
            record = {
                "segment": segment,
                "command": command,
                "returncode": rc,
                "fatal_health_signals": segment_health_signals,
                "stdout_log": str(stdout_path),
                "checkpoint_before": before_cpt,
                "checkpoint_after": after_cpt,
                "checkpoint_time_ps_before": before_time_ps,
                "checkpoint_time_ps_after": after_time_ps,
                "last_checkpoint_time_ps_before": last_checkpoint_time_ps,
                "last_step_after": after_step,
                "advanced": advanced,
                "final_gro_exists": (workdir / f"{deffnm}.gro").is_file(),
            }
            print(
                f"CrossParGen: {deffnm} segment {segment} "
                f"time_ps={after_time_ps} target_ps={target_time_ps} "
                f"advanced={advanced} returncode={rc}",
                flush=True,
            )
            segment_records.append(record)
            write_json(segment_audit_path, {"segments": segment_records})
            final_stdout_path = stdout_path
            final_rc = rc
            if after_time_ps is not None and after_time_ps > last_checkpoint_time_ps:
                last_checkpoint_time_ps = after_time_ps
            if segment_health_signals:
                fatal_health_signals = segment_health_signals
                record["recovery_action"] = "stop_unhealthy_annealing_checkpoint"
                write_json(segment_audit_path, {"segments": segment_records})
                break
            if (
                target_time_ps is not None
                and last_checkpoint_time_ps >= target_time_ps - 1.0e-3
                and cpt.is_file()
                and not (workdir / f"{deffnm}.gro").is_file()
            ):
                checkpoint_to_gro = _checkpoint_to_gro(
                    gmx_executable,
                    workdir,
                    deffnm=deffnm,
                    output_gro=f"{deffnm}.gro",
                )
                record["checkpoint_to_gro_at_target_time"] = checkpoint_to_gro
                write_json(segment_audit_path, {"segments": segment_records})
                if checkpoint_to_gro.get("returncode") == 0 and checkpoint_to_gro.get("output_exists"):
                    final_rc = 0
                    break
            if (workdir / f"{deffnm}.gro").is_file() and rc == 0:
                break
            if advanced:
                no_progress_count = 0
                continue
            no_progress_count += 1
            if no_progress_count >= no_progress_limit:
                current_time_ps = _gmx_checkpoint_time_ps(gmx_executable, cpt, workdir)
                prev_time_ps = _gmx_checkpoint_time_ps(gmx_executable, prev_cpt, workdir)
                if (
                    rewind_attempts < max_rewind_attempts
                    and cpt.is_file()
                    and prev_cpt.is_file()
                    and current_time_ps is not None
                    and prev_time_ps is not None
                    and 0.0 < prev_time_ps < current_time_ps
                ):
                    rewind_attempts += 1
                    stalled_backup = workdir / f"{deffnm}_stalled_current_rewind{rewind_attempts}.cpt"
                    shutil.copy2(cpt, stalled_backup)
                    shutil.copy2(prev_cpt, cpt)
                    last_checkpoint_time_ps = prev_time_ps
                    no_progress_count = 0
                    segment_records.append(
                        {
                            "segment": segment,
                            "recovery_action": "rewind_to_previous_checkpoint",
                            "rewind_attempt": rewind_attempts,
                            "current_checkpoint_time_ps": current_time_ps,
                            "previous_checkpoint_time_ps": prev_time_ps,
                            "stalled_checkpoint_backup": str(stalled_backup),
                            "restored_checkpoint": str(prev_cpt),
                        }
                    )
                    write_json(segment_audit_path, {"segments": segment_records})
                    continue
                break

    latest_log = _latest_matching_file(list(workdir.glob(f"{deffnm}*.log")))
    stdout_text = _read_text_if_exists(final_stdout_path)
    log_text = _read_text_if_exists(latest_log) if latest_log is not None else ""
    combined_text = log_text + "\n" + stdout_text
    cuda_shutdown_fault = bool(
        re.search(
            r"CUDA error #700|cudaErrorIllegalAddress|Freeing of the device buffer failed",
            combined_text,
            flags=re.IGNORECASE,
        )
    )
    non_cuda_bad_text = bool(
        re.search(
            r"Internal error|not finite|extremely high|Maximum force\s+=\s+(?:inf|-inf)",
            combined_text,
            flags=re.IGNORECASE,
        )
        or (
            re.search(r"Fatal error", combined_text, flags=re.IGNORECASE)
            and not cuda_shutdown_fault
        )
    )
    max_force = _parse_maximum_force(latest_log) if latest_log is not None else None
    finite_force = max_force is None or math.isfinite(float(max_force))
    target_reached = bool(
        target_time_ps is not None
        and last_checkpoint_time_ps >= target_time_ps - 1.0e-3
    )
    success = (
        grompp_rc == 0
        and (final_rc == 0 or target_reached)
        and (workdir / f"{deffnm}.gro").is_file()
        and not fatal_health_signals
        and not non_cuda_bad_text
        and finite_force
    )
    last_mdrun_command = next(
        (
            record["command"]
            for record in reversed(segment_records)
            if isinstance(record.get("command"), list)
        ),
        [],
    )
    return {
        "deffnm": deffnm,
        "grompp_command": grompp_cmd,
        "grompp_returncode": grompp_rc,
        "mdrun_command": last_mdrun_command,
        "mdrun_segment_records": segment_records,
        "mdrun_returncode": final_rc,
        "output_gro": str(workdir / f"{deffnm}.gro"),
        "log": str(latest_log) if latest_log is not None else str(workdir / f"{deffnm}.log"),
        "grompp_log": str(grompp_log),
        "stdout_log": str(final_stdout_path),
        "maximum_force": max_force,
        "last_checkpoint_time_ps": last_checkpoint_time_ps,
        "target_time_ps": target_time_ps,
        "phase_duration_ps": phase_duration_ps,
        "input_checkpoint_time_ps": input_checkpoint_time_ps,
        "target_reached": target_reached,
        "checkpoint": _checkpoint_record(cpt),
        "bad_text_detected": non_cuda_bad_text,
        "cuda_shutdown_fault_detected": cuda_shutdown_fault,
        "fatal_health_signals": fatal_health_signals,
        "unhealthy_checkpoint_reuse_blocked": bool(prior_fatal_health_signals),
        "checkpoint_to_gro": checkpoint_to_gro,
        "gpu_requested": request_gpu,
        "gpu_used": bool(re.search(r"GPU|CUDA|device #?0", combined_text, re.IGNORECASE)),
        "success": success,
        "segmented_runner": True,
        "resumed_existing_segment_record_count": first_segment_number - 1,
        "restart_provenance": current_provenance,
        "restart_provenance_matches_existing": provenance_matches,
        "restart_provenance_compatibility_mode": provenance_compatibility_mode,
        "maxh_per_segment": maxh_per_segment,
        "gromacs_wall_contract": wall_contract,
    }


def _run_gmx_grompp_mdrun(
    workdir: Path,
    *,
    gmx_executable: str,
    mdp: str,
    coordinates: str,
    topology: str,
    deffnm: str,
    ntomp: int,
    request_gpu: bool,
    maxwarn: int = 1,
) -> dict[str, Any]:
    env = os.environ.copy()
    wall_contract = preflight_gromacs_wall_contract(
        workdir / topology,
        workdir / mdp,
        audit_path=workdir / f"{deffnm}_gromacs_wall_preflight.json",
        stage=deffnm,
    )
    grompp_cmd = [
        gmx_executable,
        "grompp",
        "-f",
        mdp,
        "-c",
        coordinates,
        "-p",
        topology,
        "-o",
        f"{deffnm}.tpr",
        "-maxwarn",
        str(maxwarn),
    ]
    grompp_rc = _run_logged(grompp_cmd, workdir, workdir / f"{deffnm}_grompp.log", env=env)
    mdrun_cmd = [
        gmx_executable,
        "mdrun",
        "-ntmpi",
        "1",
        "-ntomp",
        str(ntomp),
        "-deffnm",
        deffnm,
        "-v",
    ]
    if request_gpu:
        mdrun_cmd.extend(["-nb", "gpu"])
        if deffnm == "formal_annealing":
            mdrun_cmd.extend(["-pme", "gpu", "-bonded", "gpu", "-cpt", "1.5"])
        else:
            mdrun_cmd.extend(["-pme", "cpu", "-bonded", "cpu", "-cpt", "4"])
        mdrun_cmd.extend(["-gpu_id", "0"])
    if deffnm == "formal_annealing" and (workdir / f"{deffnm}.cpt").is_file():
        mdrun_cmd.extend(["-cpi", f"{deffnm}.cpt", "-append"])
    mdrun_rc = -1
    mdrun_stdout_path = workdir / f"{deffnm}_mdrun.stdout"
    retry_records: list[dict[str, Any]] = []
    if grompp_rc == 0:
        mdrun_rc = _run_logged(mdrun_cmd, workdir, mdrun_stdout_path, env=env)
        if deffnm == "formal_annealing" and mdrun_rc != 0:
            for attempt in range(1, 4):
                checkpoint = workdir / f"{deffnm}.cpt"
                if not checkpoint.is_file():
                    retry_records.append(
                        {
                            "attempt": attempt,
                            "skipped": True,
                            "reason": "checkpoint_missing",
                        }
                    )
                    break
                retry_cmd = [*mdrun_cmd]
                if "-cpi" not in retry_cmd:
                    retry_cmd.extend(["-cpi", f"{deffnm}.cpt", "-append"])
                retry_log = workdir / f"{deffnm}_retry{attempt}_mdrun.stdout"
                retry_rc = _run_logged(retry_cmd, workdir, retry_log, env=env)
                retry_records.append(
                    {
                        "attempt": attempt,
                        "checkpoint": str(checkpoint),
                        "command": retry_cmd,
                        "returncode": retry_rc,
                        "stdout_log": str(retry_log),
                    }
                )
                if retry_rc == 0:
                    mdrun_rc = retry_rc
                    mdrun_stdout_path = retry_log
                    break
            write_json(workdir / f"{deffnm}_retry_audit.json", retry_records)
    stdout_text = mdrun_stdout_path.read_text(encoding="utf-8", errors="replace") if mdrun_stdout_path.is_file() else ""
    log_text = (workdir / f"{deffnm}.log").read_text(encoding="utf-8", errors="replace") if (workdir / f"{deffnm}.log").is_file() else ""
    max_force = _parse_maximum_force(workdir / f"{deffnm}.log")
    combined_text = log_text + "\n" + stdout_text
    bad_text = bool(
        re.search(
            r"Fatal error|Internal error|not finite|extremely high|Maximum force\s+=\s+(?:inf|-inf)",
            combined_text,
            flags=re.IGNORECASE,
        )
    )
    finite_force = max_force is None or math.isfinite(float(max_force))
    success = (
        grompp_rc == 0
        and mdrun_rc == 0
        and (workdir / f"{deffnm}.gro").is_file()
        and not bad_text
        and finite_force
    )
    return {
        "deffnm": deffnm,
        "grompp_command": grompp_cmd,
        "grompp_returncode": grompp_rc,
        "mdrun_command": mdrun_cmd if grompp_rc == 0 else [],
        "mdrun_retry_records": retry_records,
        "mdrun_returncode": mdrun_rc,
        "output_gro": str(workdir / f"{deffnm}.gro"),
        "log": str(workdir / f"{deffnm}.log"),
        "grompp_log": str(workdir / f"{deffnm}_grompp.log"),
        "stdout_log": str(mdrun_stdout_path),
        "maximum_force": max_force,
        "bad_text_detected": bad_text,
        "gpu_requested": request_gpu,
        "gpu_used": bool(re.search(r"GPU|CUDA|device #?0", combined_text, re.IGNORECASE)),
        "gromacs_wall_contract": wall_contract,
        "success": success,
    }


def _topology_total_charge(top_path: Path) -> float:
    # Topology charges are decimal input data. Binary-float accumulation over
    # many atoms can report a tiny residual for an exactly neutral system.
    total = Decimal("0")
    section = None
    with top_path.open(encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            line = raw.split(";", 1)[0].strip()
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            if section != "atoms":
                continue
            parts = line.split()
            if len(parts) < 7:
                continue
            try:
                total += Decimal(parts[6])
            except InvalidOperation:
                continue
    return float(total)


def _count_missing_parameter_messages(text: str) -> int:
    patterns = (
        r"No default .* types?",
        r"Atomtype .* not found",
        r"No such moleculetype",
        r"No default Proper Dih",
        r"No default Improper Dih",
    )
    return sum(
        1
        for line in text.splitlines()
        if any(re.search(pattern, line, flags=re.IGNORECASE) for pattern in patterns)
    )


def _strip_top_comment(line: str) -> str:
    return line.split(";", 1)[0].strip()


def _parse_atom_bonded_types(ffnonbonded: Path) -> dict[str, str]:
    bonded_type: dict[str, str] = {}
    section = None
    if not ffnonbonded.is_file():
        return bonded_type
    with ffnonbonded.open(encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            line = _strip_top_comment(raw)
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            if section != "atomtypes":
                continue
            parts = line.split()
            if len(parts) >= 2:
                bonded_type[parts[0]] = parts[1]
    return bonded_type


def _canonical_bonded_type_tuple(
    interaction: str, bonded_tuple: list[str]
) -> tuple[str, str]:
    """Canonicalize interactions that GROMACS matches in either direction."""
    forward = tuple(bonded_tuple)
    reverse = tuple(reversed(bonded_tuple))
    canonical = min(forward, reverse)
    normalized = interaction.lower()
    if len(canonical) == 4 and (
        normalized.startswith("ryckaert-bell.")
        or normalized.startswith("proper dih")
        or normalized.startswith("improper dih")
    ):
        central_bond = " ".join(sorted(canonical[1:3]))
    elif len(canonical) == 3 and normalized.startswith("angle"):
        central_bond = canonical[1]
    elif len(canonical) == 2 and normalized.startswith("bond"):
        central_bond = " ".join(sorted(canonical))
    else:
        central_bond = ""
    return " ".join(canonical), central_bond


def _audit_grompp_missing_bonded_parameters(
    topology: Path,
    grompp_log: Path,
    ffnonbonded: Path,
    out_json: Path,
    out_csv: Path,
) -> dict[str, Any]:
    """Resolve grompp missing-parameter messages to active bonded-class tuples."""
    top_lines = topology.read_text(encoding="utf-8", errors="ignore").splitlines()
    log_text = grompp_log.read_text(encoding="utf-8", errors="ignore")
    bonded_types = _parse_atom_bonded_types(ffnonbonded)
    atoms: dict[int, dict[str, Any]] = {}
    section = None
    for raw in top_lines:
        line = _strip_top_comment(raw)
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip()
            continue
        if section != "atoms":
            continue
        parts = line.split()
        if len(parts) < 5:
            continue
        try:
            atom_id = int(parts[0])
            residue_id = int(parts[2])
        except ValueError:
            continue
        atom_type = parts[1]
        atoms[atom_id] = {
            "atom_id": atom_id,
            "atom_type": atom_type,
            "bonded_type": bonded_types.get(atom_type, atom_type),
            "residue_id": residue_id,
            "residue_name": parts[3],
            "atom_name": parts[4],
        }

    error_pattern = re.compile(
        r"ERROR\s+\d+\s+\[file\s+.*?,\s+line\s+(\d+)\]:\s*\n"
        r"\s*No default\s+([^\n]+?)\s+types?",
        flags=re.IGNORECASE,
    )
    atom_arity = {
        "bond": 2,
        "angle": 3,
        "ryckaert-bell.": 4,
        "proper dih": 4,
        "improper dih": 4,
    }
    rows: list[dict[str, Any]] = []
    unresolved_messages: list[dict[str, Any]] = []
    for match in error_pattern.finditer(log_text):
        line_number = int(match.group(1))
        interaction = match.group(2).strip()
        normalized_interaction = interaction.lower()
        arity = next(
            (
                count
                for label, count in atom_arity.items()
                if normalized_interaction.startswith(label)
            ),
            None,
        )
        if arity is None or line_number < 1 or line_number > len(top_lines):
            unresolved_messages.append(
                {"line_number": line_number, "interaction": interaction}
            )
            continue
        fields = _strip_top_comment(top_lines[line_number - 1]).split()
        try:
            atom_ids = [int(value) for value in fields[:arity]]
        except (ValueError, IndexError):
            unresolved_messages.append(
                {
                    "line_number": line_number,
                    "interaction": interaction,
                    "topology_line": top_lines[line_number - 1],
                }
            )
            continue
        atom_records = [atoms.get(atom_id, {"atom_id": atom_id}) for atom_id in atom_ids]
        residues = [str(record.get("residue_name", "")) for record in atom_records]
        if any(residue == "XLK" for residue in residues):
            context = (
                "crosslinker_internal"
                if all(residue == "XLK" for residue in residues)
                else "special_bond_interface"
            )
        else:
            context = "polymer_inter_or_intra_residue"
        bonded_tuple = [str(record.get("bonded_type", "")) for record in atom_records]
        canonical_tuple, central_bond = _canonical_bonded_type_tuple(
            interaction, bonded_tuple
        )
        rows.append(
            {
                "interaction": interaction,
                "topology_line_number": line_number,
                "context": context,
                "atom_ids": " ".join(map(str, atom_ids)),
                "atom_types": " ".join(
                    str(record.get("atom_type", "")) for record in atom_records
                ),
                "bonded_type_tuple": " ".join(bonded_tuple),
                "canonical_bonded_type_tuple": canonical_tuple,
                "central_bond_or_angle_center": central_bond,
                "residue_ids": " ".join(
                    str(record.get("residue_id", "")) for record in atom_records
                ),
                "residue_names": " ".join(residues),
                "atom_names": " ".join(
                    str(record.get("atom_name", "")) for record in atom_records
                ),
            }
        )

    counts = collections.Counter(
        (row["interaction"], row["bonded_type_tuple"], row["context"])
        for row in rows
    )
    unique_rows = [
        {
            "interaction": key[0],
            "bonded_type_tuple": key[1],
            "context": key[2],
            "occurrence_count": count,
        }
        for key, count in sorted(counts.items())
    ]
    canonical_counts = collections.Counter(
        (
            row["interaction"],
            row["canonical_bonded_type_tuple"],
            row["central_bond_or_angle_center"],
            row["context"],
        )
        for row in rows
    )
    canonical_rows = [
        {
            "interaction": key[0],
            "canonical_bonded_type_tuple": key[1],
            "central_bond_or_angle_center": key[2],
            "context": key[3],
            "occurrence_count": count,
        }
        for key, count in sorted(canonical_counts.items())
    ]
    write_csv_rows(out_csv, rows)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "grompp_missing_bonded_parameter_audit",
        "topology": str(topology),
        "grompp_log": str(grompp_log),
        "ffnonbonded": str(ffnonbonded),
        "missing_occurrence_count": len(rows),
        "missing_unique_type_tuple_count": len(unique_rows),
        "missing_unique_canonical_tuple_count": len(canonical_rows),
        "unresolved_message_count": len(unresolved_messages),
        "unresolved_messages": unresolved_messages,
        "unique_missing_parameters": unique_rows,
        "canonical_missing_parameters": canonical_rows,
        "occurrence_csv": str(out_csv),
        "accepted": not rows and not unresolved_messages,
        "policy": (
            "Every active missing bonded-class tuple remains a blocker until an "
            "explicit, provenance-audited parameter source is accepted."
        ),
    }
    write_json(out_json, audit)
    return audit


def _filter_hoco_14_pairs(topology: Path, ff_dir: Path, audit_path: Path) -> dict[str, Any]:
    """Remove local HO...OS 1-4 pairs in H-O-C-O motifs before GROMACS EM."""
    lines = topology.read_text(encoding="utf-8", errors="ignore").splitlines()
    bonded_type = _parse_atom_bonded_types(ff_dir / "ffnonbonded.itp")
    section = None
    atoms: dict[int, dict[str, Any]] = {}
    bonds: list[tuple[int, int]] = []
    for raw in lines:
        line = _strip_top_comment(raw)
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip()
            continue
        parts = line.split()
        if section == "atoms" and len(parts) >= 8:
            try:
                atom_id = int(parts[0])
                residue_id = int(parts[2])
            except ValueError:
                continue
            atom_type = parts[1]
            atoms[atom_id] = {
                "type": atom_type,
                "bonded_type": bonded_type.get(atom_type, atom_type),
                "residue_id": residue_id,
                "residue": parts[3],
                "atom": parts[4],
            }
        elif section == "bonds" and len(parts) >= 2:
            try:
                atom_i = int(parts[0])
                atom_j = int(parts[1])
            except ValueError:
                continue
            bonds.append((atom_i, atom_j))

    adjacency: dict[int, set[int]] = collections.defaultdict(set)
    for atom_i, atom_j in bonds:
        adjacency[atom_i].add(atom_j)
        adjacency[atom_j].add(atom_i)

    def hoco_path(h_atom: int, os_atom: int) -> bool:
        h_record = atoms.get(h_atom)
        os_record = atoms.get(os_atom)
        if not h_record or not os_record:
            return False
        if h_record["bonded_type"] != "HO" or os_record["bonded_type"] != "OS":
            return False
        for hydroxyl_oxygen in adjacency.get(h_atom, ()):
            if atoms.get(hydroxyl_oxygen, {}).get("bonded_type") not in {"OH", "OS"}:
                continue
            for carbon in adjacency.get(hydroxyl_oxygen, ()):
                if carbon == h_atom:
                    continue
                carbon_type = str(atoms.get(carbon, {}).get("bonded_type", ""))
                if not carbon_type.startswith(("C", "CT", "CO")):
                    continue
                if os_atom in adjacency.get(carbon, ()):
                    return True
        return False

    removed_line_indices: set[int] = set()
    removed_pairs: list[dict[str, Any]] = []
    section = None
    for line_index, raw in enumerate(lines):
        line = _strip_top_comment(raw)
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip()
            continue
        if section != "pairs":
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        try:
            atom_i = int(parts[0])
            atom_j = int(parts[1])
        except ValueError:
            continue
        if hoco_path(atom_i, atom_j) or hoco_path(atom_j, atom_i):
            removed_line_indices.add(line_index)
            removed_pairs.append(
                {
                    "atom_i": atom_i,
                    "atom_j": atom_j,
                    "record_i": atoms.get(atom_i, {}),
                    "record_j": atoms.get(atom_j, {}),
                    "raw_line": raw,
                }
            )

    backup = topology.with_name(topology.stem + "_before_hoco_14_pair_filter.top")
    if removed_line_indices:
        if not backup.exists():
            shutil.copy2(topology, backup)
        filtered = [line for idx, line in enumerate(lines) if idx not in removed_line_indices]
        topology.write_text("\n".join(filtered) + "\n", encoding="utf-8")

    audit = {
        "created_at": utc_timestamp(),
        "phase": "hoco_14_pair_filter",
        "topology": str(topology),
        "backup_topology": str(backup) if removed_line_indices else None,
        "ffnonbonded": str(ff_dir / "ffnonbonded.itp"),
        "applied": bool(removed_line_indices),
        "removed_pair_count": len(removed_line_indices),
        "removed_pair_examples": removed_pairs[:20],
        "rule": "Remove explicit [ pairs ] entries where the local topology path is H-O-C-O and the endpoints are HO and OS.",
        "reason": (
            "OPLS hydroxyl hydrogens have no LJ radius; the scaled 1-4 HO...OS "
            "Coulomb attraction can collapse hemiacetal-like O-C-O motifs during "
            "ordinary GROMACS EM."
        ),
    }
    write_json(audit_path, audit)
    return audit


def _check_cu_state_special_bonds(
    top_path: Path,
    insertion_csv: Path,
    out_csv: Path,
    summary_json: Path,
) -> dict[str, Any]:
    atoms, bonds = parse_gromacs_topology(top_path)
    rows: list[dict[str, Any]] = []
    expected_pairs: set[tuple[int, int]] = set()
    expected_polymer_atoms: set[int] = set()
    expected_linker_atoms: set[int] = set()
    with insertion_csv.open(encoding="utf-8", errors="ignore", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            polymer_id = int(row["polymer_atom_serial"])
            linker_id = int(row["linker_atom_serial"])
            pair = (min(polymer_id, linker_id), max(polymer_id, linker_id))
            expected_pairs.add(pair)
            expected_polymer_atoms.add(polymer_id)
            expected_linker_atoms.add(linker_id)
            polymer_atom = atoms.get(polymer_id, {})
            linker_atom = atoms.get(linker_id, {})
            atom_match = (
                polymer_atom.get("atomname") == row["polymer_atom_name"]
                and linker_atom.get("atomname") == row["linker_atom_name"]
            )
            written = pair in bonds and atom_match
            rows.append(
                {
                    **row,
                    "topology_polymer_atom_id": polymer_id,
                    "topology_linker_atom_id": linker_id,
                    "top_polymer_atom": polymer_atom.get("atomname", ""),
                    "top_linker_atom": linker_atom.get("atomname", ""),
                    "bond_written": str(written),
                }
            )
    matched = sum(1 for row in rows if row["bond_written"] == "True")
    actual_endpoint_pairs = {
        pair
        for pair in bonds
        if (
            (pair[0] in expected_polymer_atoms and pair[1] in expected_linker_atoms)
            or (pair[1] in expected_polymer_atoms and pair[0] in expected_linker_atoms)
        )
    }
    extra_endpoint_pairs = sorted(actual_endpoint_pairs - expected_pairs)
    polymer_endpoint_degree = collections.Counter()
    linker_endpoint_degree = collections.Counter()
    for a, b in actual_endpoint_pairs:
        if a in expected_polymer_atoms:
            polymer_endpoint_degree[a] += 1
            linker_endpoint_degree[b] += 1
        else:
            polymer_endpoint_degree[b] += 1
            linker_endpoint_degree[a] += 1
    polymer_degree_violations = {
        str(atom): polymer_endpoint_degree[atom]
        for atom in sorted(expected_polymer_atoms)
        if polymer_endpoint_degree[atom] != 1
    }
    linker_degree_violations = {
        str(atom): linker_endpoint_degree[atom]
        for atom in sorted(expected_linker_atoms)
        if linker_endpoint_degree[atom] != 1
    }
    summary = {
        "created_at": utc_timestamp(),
        "checked": len(rows),
        "matched": matched,
        "missing": len(rows) - matched,
        "extra_endpoint_bonds": len(extra_endpoint_pairs),
        "extra_endpoint_bond_examples": extra_endpoint_pairs[:20],
        "polymer_endpoint_degree_violations": polymer_degree_violations,
        "linker_endpoint_degree_violations": linker_degree_violations,
        "passed": (
            matched == len(rows)
            and bool(rows)
            and not extra_endpoint_pairs
            and not polymer_degree_violations
            and not linker_degree_violations
        ),
        "missing_examples": [row for row in rows if row["bond_written"] != "True"][:10],
        "out_csv": str(out_csv),
    }
    write_csv_rows(out_csv, rows)
    write_json(summary_json, summary)
    return summary


def _apply_cu_state_cross_special_bond_impropers(
    top_path: Path,
    insertion_csv: Path,
    template_path: Path,
    audit_path: Path,
    *,
    special_parameter_path: Path | None = None,
) -> dict[str, Any]:
    if not template_path.is_file():
        result = {
            "accepted": False,
            "added_count": 0,
            "reason": f"Missing cross-special-bond improper templates: {template_path}",
        }
        write_json(audit_path, result)
        return result
    templates = read_json(template_path).get("templates", [])
    legacy_endpoint_identity_restored = 0
    if templates and any(not row.get("linker_atom_name") for row in templates):
        parameter_rows = []
        if special_parameter_path is not None and special_parameter_path.is_file():
            parameter_rows = read_json(special_parameter_path).get("rows", [])
        endpoint_lookup: dict[tuple[Any, ...], str] = {}
        for row in parameter_rows:
            if row.get("kind") != "improper":
                continue
            atom_refs = [tuple(value) for value in row.get("atom_refs", [])]
            linker_atoms = [value for value in atom_refs if value[0] == "XLINK"]
            branch_atoms = [
                value for value in atom_refs if str(value[0]).endswith("_BRANCH")
            ]
            key_refs = [tuple(value) for value in row.get("key_atom_refs", [])]
            if len(linker_atoms) != 1 or len(branch_atoms) != 3 or len(key_refs) != 4:
                continue
            center = key_refs[1]
            key = (
                center[0],
                center[1],
                tuple(
                    "<SPECIAL_BOND_ATOM>" if value[0] == "XLINK" else value[1]
                    for value in atom_refs
                ),
                int(row["function"]),
                tuple(float(value) for value in row["parameters"]),
            )
            prior = endpoint_lookup.setdefault(key, linker_atoms[0][1])
            if prior != linker_atoms[0][1]:
                raise ValueError(
                    "Conflicting linker endpoint identities for a cross-special-bond "
                    f"improper template: {key}"
                )
        for template in templates:
            if template.get("linker_atom_name"):
                continue
            key = (
                template["target_state"],
                template["center"],
                tuple(template["atoms"]),
                int(template.get("function", 4)),
                tuple(float(value) for value in template.get("parameters", [])),
            )
            endpoint = endpoint_lookup.get(key)
            if endpoint:
                template["linker_atom_name"] = endpoint
                legacy_endpoint_identity_restored += 1
    if not templates:
        result = {
            "created_at": utc_timestamp(),
            "phase": "cu_state_cross_special_bond_improper_augmentation",
            "topology": str(top_path),
            "template_path": str(template_path),
            "template_count": 0,
            "insertion_endpoint_count": len(read_csv_rows(insertion_csv)),
            "added_count": 0,
            "failure_count": 0,
            "rows": [],
            "accepted": True,
            "reason": (
                "The parameterized reaction graph contains no cross-special-bond "
                "improper; no topology augmentation is required."
            ),
        }
        write_json(audit_path, result)
        return result
    atoms, _bonds = parse_gromacs_topology(top_path)
    identity_to_id = {
        (int(row["resid"]), str(row["resname"]), str(row["atomname"])): atom_id
        for atom_id, row in atoms.items()
    }
    insertion_rows = read_csv_rows(insertion_csv)
    output_rows: list[dict[str, Any]] = []
    lines = [
        "",
        "[ dihedrals ]",
        "; CrossParGen graph-derived cross-special-bond planarity impropers",
    ]
    for insertion in insertion_rows:
        matching = [
            template
            for template in templates
            if str(template["gromacs_residue_name"])
            == str(insertion["polymer_residue_name"])
            and str(template["center"]) == str(insertion["polymer_atom_name"])
            and (
                not template.get("linker_atom_name")
                or str(template["linker_atom_name"])
                == str(insertion["linker_atom_name"])
            )
        ]
        if len(matching) != 1:
            output_rows.append(
                {
                    "link_id": insertion.get("link_id", ""),
                    "side": insertion.get("side", ""),
                    "status": "template_match_error",
                    "template_match_count": len(matching),
                    "polymer_residue_number": insertion.get(
                        "polymer_residue_number", ""
                    ),
                    "polymer_residue_name": insertion.get("polymer_residue_name", ""),
                    "polymer_atom_name": insertion.get("polymer_atom_name", ""),
                }
            )
            continue
        template = matching[0]
        polymer_resid = int(insertion["polymer_residue_number"])
        polymer_resname = str(insertion["polymer_residue_name"])
        linker_atom_id = int(insertion["linker_atom_serial"])
        atom_ids: list[int | None] = []
        atom_identities: list[list[Any]] = []
        for token in template["atoms"]:
            if token == "<SPECIAL_BOND_ATOM>":
                atom_ids.append(linker_atom_id)
                atom_identities.append(
                    [
                        int(insertion["linker_residue_number"]),
                        insertion["linker_residue_name"],
                        insertion["linker_atom_name"],
                    ]
                )
                continue
            identity = (polymer_resid, polymer_resname, str(token))
            atom_ids.append(identity_to_id.get(identity))
            atom_identities.append(list(identity))
        missing = [
            identity
            for atom_id, identity in zip(atom_ids, atom_identities, strict=True)
            if atom_id is None
        ]
        status = "missing_atoms" if missing else "added"
        if not missing:
            if template.get("parameters") is not None:
                parameter_text = " ".join(
                    f"{float(value):.10g}" for value in template["parameters"]
                )
                lines.append(
                    "    "
                    + "    ".join(str(atom_id) for atom_id in atom_ids)
                    + f"    {int(template.get('function', 4))}    {parameter_text}"
                    + " ; LigParGen/BOSS cross-special-bond improper"
                )
            else:
                lines.append(
                    "    "
                    + "    ".join(str(atom_id) for atom_id in atom_ids)
                    + f"    1    {template['macro']}"
                )
        output_rows.append(
            {
                "link_id": insertion.get("link_id", ""),
                "side": insertion.get("side", ""),
                "status": status,
                "template_match_count": 1,
                "polymer_residue_number": polymer_resid,
                "polymer_residue_name": polymer_resname,
                "polymer_atom_name": insertion["polymer_atom_name"],
                "linker_atom_serial": linker_atom_id,
                "atom_ids": atom_ids,
                "atom_identities": atom_identities,
                "missing_atom_identities": missing,
                "macro": template["macro"],
                "function": template.get("function", 1),
                "parameters": template.get("parameters"),
                "parameter_source": template.get(
                    "parameter_source", "native_gromacs_parameter"
                ),
                "source_linker_atom_name": template.get("linker_atom_name", ""),
                "chemical_class": template["chemical_class"],
            }
        )
    added = [row for row in output_rows if row["status"] == "added"]
    accepted = bool(insertion_rows) and len(added) == len(insertion_rows)
    if accepted:
        topology_text = top_path.read_text(encoding="utf-8", errors="replace")
        marker = "[ system ]"
        addition = "\n".join(lines) + "\n\n"
        if marker not in topology_text:
            raise ValueError(f"Cannot locate [ system ] insertion point in {top_path}")
        backup = top_path.with_name(top_path.stem + "_before_cross_impropers.top")
        if not backup.exists():
            shutil.copy2(top_path, backup)
        top_path.write_text(topology_text.replace(marker, addition + marker, 1), encoding="utf-8")
    result = {
        "created_at": utc_timestamp(),
        "phase": "cu_state_cross_special_bond_improper_augmentation",
        "topology": str(top_path),
        "template_path": str(template_path),
        "template_count": len(templates),
        "insertion_endpoint_count": len(insertion_rows),
        "added_count": len(added),
        "failure_count": len(output_rows) - len(added),
        "legacy_endpoint_identity_restored": legacy_endpoint_identity_restored,
        "allowed_non_rtp_interactions": [
            {
                "kind": "improper",
                "atom_ids": row["atom_ids"],
                "function": row["function"],
                "parameters": row["parameters"],
                "parameter_source": row["parameter_source"],
                "source_linker_atom_name": row["source_linker_atom_name"],
            }
            for row in added
        ],
        "rows": output_rows,
        "accepted": accepted,
    }
    write_json(audit_path, result)
    return result


def run_cu_state_topology_gate(
    package_dir: Path,
    raw_audit: dict[str, Any],
    *,
    system: str,
    gmx_executable: str = "gmx",
    pbc_dimensions: str = "xy",
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    normalized_path = package_dir / "normalized_chemical_input.json"
    normalized = read_json(normalized_path) if normalized_path.is_file() else {}
    academic_backend = normalized.get("force_field_backend")
    ff_dir = _single_forcefield_dir(package_dir)
    ff_name = ff_dir.name.removesuffix(".ff")
    raw_dir, raw_pdb, insertion_csv = _raw_build_paths(raw_audit, package_dir)
    probe_dir = raw_dir / "pdb2gmx_probe_current_resp"
    probe_dir.mkdir(parents=True, exist_ok=True)
    reimaged_pdb = raw_dir / f"{raw_pdb.stem}_pdb2gmx_reimaged.pdb"
    reimage_audit = _reimage_crosslink_endpoints_for_pdb2gmx(
        raw_pdb,
        insertion_csv,
        reimaged_pdb,
        pbc_dimensions=pbc_dimensions,
    )
    pdb2gmx_input = reimaged_pdb if reimage_audit.get("success") else raw_pdb
    top_path = probe_dir / f"system{system}_topol.top"
    gro_path = probe_dir / f"system{system}_pdb2gmx.gro"
    mdp_path = probe_dir / "em_probe.mdp"
    tpr_path = probe_dir / "em_probe.tpr"
    _write_probe_mdp(mdp_path)

    env = os.environ.copy()
    env["GMXLIB"] = str((package_dir / "generated_forcefield").resolve())
    pdb2gmx_cmd = [
        gmx_executable,
        "pdb2gmx",
        "-f",
        str(pdb2gmx_input),
        "-o",
        str(gro_path.name),
        "-p",
        str(top_path.name),
        "-ff",
        ff_name,
        "-water",
        "none",
        "-merge",
        "all",
    ]
    pdb2gmx_rc = _run_logged(
        pdb2gmx_cmd,
        probe_dir,
        probe_dir / "pdb2gmx.log",
        env=env,
    )
    linear_nitrile_filter: dict[str, Any] = {
        "applied": False,
        "reason": "not_boss_direct_or_pdb2gmx_failed",
    }
    if pdb2gmx_rc == 0 and academic_backend == "boss-direct":
        linear_nitrile_filter = suppress_boss_linear_nitrile_dihedrals(
            [top_path, *sorted(probe_dir.glob("topol_*.itp"))],
            probe_dir / f"system{system}_boss_linear_nitrile_torsion_audit.json",
        )
        linear_nitrile_filter["applied"] = True

    specbond_summary: dict[str, Any] = {"passed": False, "reason": "pdb2gmx_not_run"}
    improper_augmentation: dict[str, Any] = {
        "accepted": False,
        "reason": "pdb2gmx_not_run",
    }
    improper_written_audit: dict[str, Any] = {
        "accepted": False,
        "reason": "pdb2gmx_not_run",
    }
    hoco_pair_filter: dict[str, Any] = {"applied": False, "reason": "pdb2gmx_not_run"}
    effective_parameter_installation: dict[str, Any] = {
        "accepted": False,
        "reason": "pdb2gmx_not_run",
    }
    ligpargen_topology_gate: dict[str, Any] = {
        "accepted": True,
        "applied": False,
        "reason": "package_is_not_ligpargen_full",
    }
    grompp_rc = -1
    missing_params = -1
    missing_parameter_audit: dict[str, Any] = {
        "accepted": False,
        "reason": "grompp_not_run",
    }
    if pdb2gmx_rc == 0 and top_path.is_file() and gro_path.is_file():
        specbond_summary = _check_cu_state_special_bonds(
            top_path,
            insertion_csv,
            probe_dir / f"system{system}_specbond_written_check.csv",
            probe_dir / f"system{system}_specbond_written_check.json",
        )
        if specbond_summary.get("passed"):
            improper_augmentation = _apply_cu_state_cross_special_bond_impropers(
                top_path,
                insertion_csv,
                package_dir
                / "generated_forcefield/cu_state_cross_special_bond_improper_templates.json",
                probe_dir / f"system{system}_cross_special_bond_improper_audit.json",
                special_parameter_path=(
                    package_dir
                    / backend_root_name(str(academic_backend))
                    / "cross_special_bond_parameters.json"
                    if academic_backend in SUPPORTED_ACADEMIC_OPLS_BACKENDS
                    else None
                ),
            )
        else:
            improper_augmentation = {
                "accepted": False,
                "added_count": 0,
                "blocked": True,
                "reason": (
                    "Cross-special-bond impropers are not written until every "
                    "expected pdb2gmx special bond is present."
                ),
                "specbond_missing": specbond_summary.get("missing"),
            }
            write_json(
                probe_dir / f"system{system}_cross_special_bond_improper_audit.json",
                improper_augmentation,
            )
        hoco_pair_filter = _filter_hoco_14_pairs(
            top_path,
            ff_dir,
            probe_dir / f"system{system}_hoco_14_pair_filter_audit.json",
        )
        effective_spec = (
            package_dir
            / "generated_forcefield/effective_central_bond_parameters.json"
        )
        if effective_spec.is_file():
            effective_parameter_installation = (
                install_effective_central_bond_parameters(
                    top_path,
                    ff_dir / "ffnonbonded.itp",
                    insertion_csv,
                    effective_spec,
                    probe_dir
                    / f"system{system}_effective_central_bond_installation_audit.json",
                )
            )
        else:
            effective_parameter_installation = {
                "accepted": True,
                "applied": False,
                "reason": "package_has_no_effective_central_bond_parameter_spec",
            }
        academic_package = academic_backend in SUPPORTED_ACADEMIC_OPLS_BACKENDS
        if (
            academic_package
            and specbond_summary.get("passed")
            and improper_augmentation.get("accepted")
        ):
            try:
                ligpargen_topology_gate = _run_academic_opls_topology_gate(
                    package_dir,
                    probe_dir,
                    topology_path=top_path,
                    allowed_non_rtp_rows=improper_augmentation.get(
                        "allowed_non_rtp_interactions", []
                    ),
                )
                improper_written_audit = {
                    "accepted": bool(ligpargen_topology_gate.get("accepted")),
                    "source": f"{backend_root_name(str(academic_backend))}_explicit_topology_gate",
                    "audit": ligpargen_topology_gate,
                }
            except RuntimeError as exc:
                ligpargen_topology_gate = {
                    "accepted": False,
                    "applied": True,
                    "reason": str(exc),
                }
                improper_written_audit = {
                    "accepted": False,
                    "blocked": True,
                    "reason": f"{academic_backend} strict topology gate failed.",
                    "error": str(exc),
                }
        elif specbond_summary.get("passed") and improper_augmentation.get("accepted"):
            try:
                improper_written_audit = audit_rtp_topology_impropers(
                    ff_dir / "aminoacids.rtp",
                    top_path,
                    probe_dir / f"system{system}_improper_expected_vs_written_audit.json",
                    special_template_path=(
                        package_dir
                        / "generated_forcefield/cu_state_cross_special_bond_improper_templates.json"
                    ),
                    insertion_csv=insertion_csv,
                )
            except ValueError as exc:
                improper_written_audit = {
                    "accepted": False,
                    "blocked": True,
                    "reason": "Improper graph-center validation failed.",
                    "error": str(exc),
                }
                write_json(
                    probe_dir / f"system{system}_improper_expected_vs_written_audit.json",
                    improper_written_audit,
                )
        else:
            improper_written_audit = {
                "accepted": False,
                "blocked": True,
                "reason": "Improper audit blocked by missing special bonds or augmentation failure.",
            }
            write_json(
                probe_dir / f"system{system}_improper_expected_vs_written_audit.json",
                improper_written_audit,
            )
        grompp_cmd = [
            gmx_executable,
            "grompp",
            "-f",
            str(mdp_path.name),
            "-c",
            str(gro_path.name),
            "-p",
            str(top_path.name),
            "-o",
            str(tpr_path.name),
            "-maxwarn",
            "2",
        ]
        grompp_rc = _run_logged(
            grompp_cmd,
            probe_dir,
            probe_dir / "grompp.log",
            env=env,
        )
        grompp_text = (probe_dir / "grompp.log").read_text(encoding="utf-8", errors="ignore")
        missing_params = _count_missing_parameter_messages(grompp_text)
        missing_parameter_audit = _audit_grompp_missing_bonded_parameters(
            top_path,
            probe_dir / "grompp.log",
            ff_dir / "ffnonbonded.itp",
            probe_dir / f"system{system}_missing_bonded_parameter_audit.json",
            probe_dir / f"system{system}_missing_bonded_parameter_occurrences.csv",
        )

    total_charge = _topology_total_charge(top_path) if top_path.is_file() else None
    success = (
        pdb2gmx_rc == 0
        and grompp_rc == 0
        and missing_params == 0
        and bool(specbond_summary.get("passed"))
        and bool(improper_augmentation.get("accepted"))
        and bool(improper_written_audit.get("accepted"))
        and bool(effective_parameter_installation.get("accepted"))
        and bool(ligpargen_topology_gate.get("accepted"))
    )
    if success:
        _ensure_workdir_forcefield_alias(raw_dir, ff_dir)
        shutil.copy2(gro_path, raw_dir / "conf.gro")
        topology_bundle_publication = materialize_topology_bundle(
            top_path,
            raw_dir / "topol.top",
            resolver_roots=[ff_dir.parent],
            audit_path=package_dir / "topology_bundle_publication_audit.json",
            stage="pdb2gmx_topology_bundle_publication",
        )
        write_json(
            raw_dir / "topology_bundle_publication_audit.json",
            topology_bundle_publication,
        )
        write_json(
            package_dir / "packing_audit.json",
            {
                "created_at": utc_timestamp(),
                "phase": "dry2d_integrated_packing_alias",
                "success": True,
                "target_dir": str(raw_dir),
                "target_label": f"system{system}_dry2d_integrated",
                "raw_pdb": str(raw_pdb),
                "coordinates": str(raw_dir / "conf.gro"),
                "topology": str(raw_dir / "topol.top"),
            },
        )

    topology_bundle_publication = (
        read_json(package_dir / "topology_bundle_publication_audit.json")
        if (package_dir / "topology_bundle_publication_audit.json").is_file()
        else {
            "accepted": False,
            "applied": False,
            "reason": "topology_gate_not_successful",
        }
    )
    product_charge = int(
        normalized.get("charge_constraints", {}).get(
            "crosslinked_product_target_charge"
        )
        or 0
    )
    requested_counterion_species = str(
        normalized.get("charge_constraints", {}).get("counterion_species")
        or "AUTO"
    )
    counterion_species = resolve_counterion_species(
        product_charge,
        requested_counterion_species,
    )
    expected_counterions = counterion_count_for_charge(
        product_charge,
        int(raw_audit.get("crosslinks", 0)),
        counterion_species,
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_cu_state_topology_gate",
        "system": system,
        "success": success,
        "pdb2gmx_returncode": pdb2gmx_rc,
        "grompp_returncode": grompp_rc,
        "grompp_used_maxwarn": 2,
        "missing_params": missing_params,
        "missing_bonded_parameter_audit": missing_parameter_audit,
        "total_charge_e": round(total_charge, 6) if total_charge is not None else None,
        "expected_counterions": expected_counterions,
        "counterion_species": counterion_species,
        **(
            {"expected_counterions_cl": expected_counterions}
            if counterion_species == "CL"
            else {}
        ),
        "forcefield": str(ff_dir),
        "forcefield_name": ff_name,
        "probe_dir": str(probe_dir),
        "raw_pdb": str(raw_pdb),
        "pdb2gmx_input_pdb": str(pdb2gmx_input),
        "pdb2gmx_reimage": reimage_audit,
        "topology": str(top_path),
        "coordinates": str(gro_path),
        "published_topology": str(raw_dir / "topol.top"),
        "published_coordinates": str(raw_dir / "conf.gro"),
        "topology_bundle_publication": topology_bundle_publication,
        "topology_bundle_policy_version": TOPOLOGY_BUNDLE_POLICY_VERSION,
        "em_probe_tpr": str(tpr_path),
        "specbond_check": specbond_summary,
        "cross_special_bond_improper_augmentation": improper_augmentation,
        "improper_expected_vs_written": improper_written_audit,
        "academic_opls_explicit_topology_gate": ligpargen_topology_gate,
        "boss_linear_nitrile_torsion_filter": linear_nitrile_filter,
        "hoco_14_pair_filter": hoco_pair_filter,
        "effective_central_bond_parameter_installation": effective_parameter_installation,
        "commands": {"pdb2gmx": pdb2gmx_cmd},
        "caveats": [
            "This is the raw +charged topology probe; the counterion-neutralized production gate still must run.",
            "grompp uses -maxwarn 2 only for expected raw non-neutral charge and raw-geometry warnings.",
            "HO...OS 1-4 pairs in confirmed H-O-C-O motifs are filtered before GROMACS EM to avoid hydroxyl-H/ether-O collapse.",
        ],
    }
    write_json(package_dir / "copolymer_topology_audit.json", audit)
    write_json(package_dir / f"system{system}_current_resp_topology_parameter_probe_audit.json", audit)
    return audit


def _read_gro_coordinates(path: Path) -> tuple[list[str], int, np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8").splitlines()
    atom_count = int(lines[1].strip())
    coords = []
    for line in lines[2 : 2 + atom_count]:
        coords.append([float(line[20:28]), float(line[28:36]), float(line[36:44])])
    box = np.array([float(value) for value in lines[-1].split()], dtype=float)
    return lines, atom_count, np.array(coords, dtype=float), box


def _gro_atom_line(
    resid: int,
    resname: str,
    atom_name: str,
    atom_id: int,
    xyz_nm: np.ndarray,
) -> str:
    return (
        f"{resid % 100000:5d}{resname:<5s}{atom_name:>5s}{atom_id % 100000:5d}"
        f"{xyz_nm[0]:8.3f}{xyz_nm[1]:8.3f}{xyz_nm[2]:8.3f}"
    )


def _system_seed_offset(system: str) -> int:
    try:
        return int(system)
    except ValueError:
        digest = hashlib.sha256(system.encode("utf-8")).digest()
        return int.from_bytes(digest[:4], byteorder="big", signed=False)


def _count_gro_resname(path: Path, resname: str) -> int:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    atom_count = int(lines[1].strip())
    return sum(
        line[5:10].strip() == resname
        for line in lines[2 : 2 + atom_count]
    )


def _count_topology_molecules(path: Path, molecule_name: str) -> int:
    section = ""
    count = 0
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line.strip("[]").strip().lower()
            continue
        if section != "molecules":
            continue
        parts = line.split()
        if len(parts) >= 2 and parts[0] == molecule_name:
            count += int(parts[1])
    return count


def _remove_gro_resname_in_place(path: Path, resname: str) -> dict[str, Any]:
    """Remove one free-residue population while preserving all other coordinates."""

    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Malformed GRO file: {path}")
    atom_count = int(lines[1].strip())
    atom_lines = lines[2 : 2 + atom_count]
    if len(atom_lines) != atom_count:
        raise ValueError(f"Truncated GRO file: {path}")
    kept = [line for line in atom_lines if line[5:10].strip() != resname]
    removed = atom_count - len(kept)
    renumbered = [
        f"{line[:15]}{index % 100000:5d}{line[20:]}"
        for index, line in enumerate(kept, start=1)
    ]
    box_line = lines[2 + atom_count]
    path.write_text(
        "\n".join([lines[0], str(len(renumbered)), *renumbered, box_line]) + "\n",
        encoding="utf-8",
    )
    return {
        "path": str(path),
        "resname": resname,
        "original_atom_count": atom_count,
        "removed_atom_count": removed,
        "remaining_atom_count": len(renumbered),
        "output_sha256": _sha256_file(path),
    }


def _remove_topology_molecule_in_place(
    path: Path,
    molecule_name: str,
) -> dict[str, Any]:
    """Remove molecule-count rows from [ molecules ] without changing includes."""

    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    section = ""
    removed_count = 0
    kept: list[str] = []
    for raw in lines:
        logical = raw.split(";", 1)[0].strip()
        if logical.startswith("[") and logical.endswith("]"):
            section = logical.strip("[]").strip().lower()
            kept.append(raw)
            continue
        parts = logical.split()
        if (
            section == "molecules"
            and len(parts) >= 2
            and parts[0] == molecule_name
        ):
            removed_count += int(parts[1])
            continue
        kept.append(raw)
    path.write_text("\n".join(kept) + "\n", encoding="utf-8")
    return {
        "path": str(path),
        "molecule_name": molecule_name,
        "removed_molecule_count": removed_count,
        "output_sha256": _sha256_file(path),
    }


def audit_existing_chloride_counterions(
    package_dir: Path,
    topology: dict[str, Any],
    *,
    system: str,
    count: int,
    gro_path: Path,
    top_path: Path,
    phase: str,
    counterion_species: str = "CL",
) -> dict[str, Any]:
    counterion_species, model = _validate_counterion_contract(
        count=count,
        counterion_species=counterion_species,
        source_charge_e=topology.get("total_charge_e"),
    )
    if counterion_species == NO_COUNTERION_SPECIES:
        gro_counts = {
            species: _count_gro_resname(gro_path, species)
            for species in BOSS51_COUNTERIONS
        }
        topology_counts = {
            species: _count_topology_molecules(top_path, species)
            for species in BOSS51_COUNTERIONS
        }
        gro_count = sum(gro_counts.values()) if gro_path.is_file() else -1
        topology_count = (
            sum(topology_counts.values()) if top_path.is_file() else -1
        )
        counterion_charge = 0.0
    else:
        gro_counts = {
            counterion_species: _count_gro_resname(gro_path, counterion_species)
        }
        topology_counts = {
            counterion_species: _count_topology_molecules(
                top_path, counterion_species
            )
        }
        gro_count = gro_counts[counterion_species] if gro_path.is_file() else -1
        topology_count = (
            topology_counts[counterion_species] if top_path.is_file() else -1
        )
        counterion_charge = float(model["charge"])
    source_charge = topology.get("total_charge_e")
    effective_total_charge = None
    if source_charge is not None and topology_count >= 0:
        effective_total_charge = Decimal(str(source_charge)) + (
            Decimal(topology_count) * Decimal(str(counterion_charge))
        )
    neutral_charge_passed = bool(
        effective_total_charge is not None
        and (
            abs(effective_total_charge) <= COUNTERION_CHARGE_TOLERANCE_E
            if counterion_species == NO_COUNTERION_SPECIES
            else effective_total_charge == Decimal("0")
        )
    )
    passed = (
        gro_count == count
        and topology_count == count
        and neutral_charge_passed
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": phase,
        "system": system,
        "passed": passed,
        "counterion": counterion_species,
        "expected_counterion_count": count,
        "counterion_count": gro_count,
        "gro_counterion_count": gro_count,
        "topology_counterion_count": topology_count,
        "counterion_charge_e": counterion_charge,
        "known_counterion_gro_counts": gro_counts,
        "known_counterion_topology_counts": topology_counts,
        "source_crosslinked_topology_charge_e": source_charge,
        "effective_total_charge_e": (
            str(effective_total_charge) if effective_total_charge is not None else None
        ),
        "expected_neutral_charge_e": (
            str(effective_total_charge) if effective_total_charge is not None else None
        ),
        "coordinates": str(gro_path),
        "topology": str(top_path),
    }
    write_json(package_dir / f"system{system}_{phase}.json", audit)
    return audit


def _validate_counterion_contract(
    *,
    count: int,
    counterion_species: str,
    source_charge_e: Any,
) -> tuple[str, dict[str, Any] | None]:
    """Validate the neutral no-ion state separately from real ion models."""

    count = int(count)
    species = str(counterion_species).strip().upper()
    if count < 0:
        raise ValueError("Counterion count must not be negative")
    if count == 0:
        if species != NO_COUNTERION_SPECIES:
            raise ValueError(
                "Zero-counterion systems must declare counterion species NONE"
            )
        if source_charge_e is None:
            raise ValueError(
                "Zero-counterion systems require an audited source topology charge"
            )
        try:
            source_charge = Decimal(str(source_charge_e))
        except InvalidOperation as exc:
            raise ValueError(
                f"Invalid source topology charge: {source_charge_e!r}"
            ) from exc
        if abs(source_charge) > COUNTERION_CHARGE_TOLERANCE_E:
            raise ValueError(
                "Counterion contract mismatch: species NONE/count 0 requires "
                f"a neutral source topology, observed charge={source_charge_e}"
            )
        return NO_COUNTERION_SPECIES, None
    if species == NO_COUNTERION_SPECIES:
        raise ValueError(
            "Counterion contract mismatch: positive counterion count cannot use NONE"
        )
    species = normalize_counterion_species(species)
    return species, boss51_counterion_model(species)


def _counterion_resnames(count: int, counterion_species: str) -> tuple[str, ...]:
    return () if int(count) == 0 else (str(counterion_species).strip().upper(),)


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _publish_file_if_changed(source: Path, destination: Path) -> bool:
    """Atomically publish a file without overwriting identical read-only data."""

    source = source.resolve()
    destination = destination.resolve()
    if source == destination:
        return False
    if destination.is_file() and _sha256_file(source) == _sha256_file(destination):
        return False
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        prefix=f".{destination.name}.",
        suffix=".tmp",
        dir=destination.parent,
        delete=False,
    ) as handle:
        temporary = Path(handle.name)
    try:
        shutil.copy2(source, temporary)
        os.replace(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)
    return True


def _counterion_insertion_config(
    *,
    system: str,
    count: int,
    placement_seed: int,
    min_distance_nm: float,
    pbc_dimensions: str,
    box_nm: list[float],
    counterion_species: str = "CL",
) -> dict[str, Any]:
    counterion_species = str(counterion_species).strip().upper()
    if int(count) == 0:
        if counterion_species != NO_COUNTERION_SPECIES:
            raise ValueError(
                "Zero-counterion insertion config requires species NONE"
            )
    else:
        counterion_species = normalize_counterion_species(counterion_species)
    required_wall_clearance_nm = (
        DRY2D_COUNTERION_PLACEMENT_MARGIN_NM
        if pbc_dimensions == "xy"
        else 0.0
    )
    config = {
        "policy_version": COUNTERION_INSERTION_POLICY_VERSION,
        "wall_policy_version": DRY2D_WALL_CLEARANCE_POLICY_VERSION,
        "wall_model": (
            dry2d_lammps_wall_model() if pbc_dimensions == "xy" else None
        ),
        "clearance_semantics": "counterion_placement_margin",
        "system": system,
        "count": count,
        "placement_seed": placement_seed,
        "minimum_requested_distance_nm": min_distance_nm,
        "pbc_dimensions": pbc_dimensions,
        "box_nm": [round(float(value), 6) for value in box_nm],
        "required_wall_clearance_nm": required_wall_clearance_nm,
        "z_sampling_interval_nm": [
            required_wall_clearance_nm,
            float(box_nm[2]) - required_wall_clearance_nm,
        ],
    }
    # Preserve legacy chloride config hashes while binding non-default species.
    if counterion_species != "CL":
        config["counterion_species"] = counterion_species
    return config


def _canonical_payload_sha256(payload: dict[str, Any]) -> str:
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode(
        "utf-8"
    )
    return hashlib.sha256(encoded).hexdigest()


def _write_counterion_insertion_audit(
    package_dir: Path,
    system: str,
    audit: dict[str, Any],
) -> None:
    recorded = dict(audit)
    for key in ("source_gro", "output_gro", "source_topology", "output_topology"):
        value = audit.get(key)
        if value:
            recorded[key] = _package_audit_path(package_dir, Path(str(value)))
    value = audit.get("post_pdb2gmx_xlink_wall_audit_path")
    if value:
        recorded["post_pdb2gmx_xlink_wall_audit_path"] = _package_audit_path(
            package_dir, Path(str(value))
        )
    write_json(
        package_dir / f"system{system}_counterion_insertion_audit.json",
        recorded,
    )


def _record_no_counterion_insertion(
    package_dir: Path,
    topology: dict[str, Any],
    *,
    system: str,
    source_gro: Path,
    installed_top: Path,
    seed: int,
    min_distance_nm: float,
    pbc_dimensions: str,
) -> dict[str, Any]:
    """Publish an immutable, resumable success audit for a neutral network."""

    if not source_gro.is_file():
        raise FileNotFoundError(source_gro)
    if not installed_top.is_file():
        raise FileNotFoundError(installed_top)
    _lines, atom_count, _coords, box = _read_gro_coordinates(source_gro)
    xlink_wall_audit = (
        audit_gro_residue_wall_margin(
            source_gro,
            residue_names=("XLK",),
            required_margin_nm=DRY2D_XLINK_PLACEMENT_MARGIN_A / 10.0,
            target_height_nm=float(box[2]),
        )
        if pbc_dimensions == "xy"
        else {
            "accepted": True,
            "policy": "not_applicable_periodic_3d_bulk",
            "pbc_dimensions": pbc_dimensions,
            "residue_names": ["XLK"],
            "required_margin_nm": 0.0,
            "violation_count": 0,
            "violations": [],
        }
    )
    xlink_wall_audit_path = (
        package_dir / f"system{system}_post_pdb2gmx_xlink_wall_audit.json"
    )
    write_json(xlink_wall_audit_path, xlink_wall_audit)
    if not xlink_wall_audit["accepted"]:
        raise RuntimeError(
            "post_pdb2gmx_xlink_wall_margin_failed: final XLK atoms cannot "
            "satisfy the endpoint-axis placement margin"
        )

    placement_seed = (seed + _system_seed_offset(system)) % (2**32)
    insertion_config = _counterion_insertion_config(
        system=system,
        count=0,
        placement_seed=placement_seed,
        min_distance_nm=min_distance_nm,
        pbc_dimensions=pbc_dimensions,
        box_nm=[float(value) for value in box],
        counterion_species=NO_COUNTERION_SPECIES,
    )
    state = audit_existing_chloride_counterions(
        package_dir,
        topology,
        system=system,
        count=0,
        gro_path=source_gro,
        top_path=installed_top,
        phase="counterion_noop_state_audit",
        counterion_species=NO_COUNTERION_SPECIES,
    )
    if not state["passed"]:
        raise ValueError(
            "Neutral no-counterion state contains ions or has non-zero charge"
        )
    source_gro_hash = _sha256_file(source_gro)
    source_top_hash = _sha256_file(installed_top)
    audit = {
        **state,
        "created_at": utc_timestamp(),
        "phase": "dry2d_counterion_insertion",
        "system": system,
        "executed": False,
        "skipped": True,
        "no_op": True,
        "passed": True,
        "source_gro": str(source_gro),
        "output_gro": str(source_gro),
        "source_topology": str(installed_top),
        "output_topology": str(installed_top),
        "counterion": NO_COUNTERION_SPECIES,
        "counterion_count": 0,
        "counterion_charge_e": 0.0,
        "source_topology_charge_e": topology.get("total_charge_e"),
        "expected_neutral_charge_e": float(topology["total_charge_e"]),
        "placement_seed": placement_seed,
        "minimum_requested_distance_nm": min_distance_nm,
        "clearance_pbc_dimensions": pbc_dimensions,
        "pbc_dimensions": pbc_dimensions,
        "counterion_insertion_policy_version": COUNTERION_INSERTION_POLICY_VERSION,
        "wall_clearance_policy_version": DRY2D_WALL_CLEARANCE_POLICY_VERSION,
        "required_wall_clearance_nm": insertion_config[
            "required_wall_clearance_nm"
        ],
        "minimum_counterion_wall_distance_nm": None,
        "counterion_wall_clearance_passed": True,
        "z_sampling_interval_nm": insertion_config["z_sampling_interval_nm"],
        "wall_clearance_audit": {
            "accepted": True,
            "counterion_wall_clearance_passed": True,
            "counterion_count": 0,
            "reason": "not_applicable_no_counterions",
        },
        "pre_insertion_centering": {
            "accepted": True,
            "executed": False,
            "reason": "neutral_no_counterion_passthrough",
        },
        "post_pdb2gmx_xlink_wall_audit": xlink_wall_audit,
        "post_pdb2gmx_xlink_wall_audit_path": str(xlink_wall_audit_path),
        "insertion_config": insertion_config,
        "insertion_config_sha256": _canonical_payload_sha256(insertion_config),
        "placement_trials": 0,
        "placement_distance_index": "not_applicable_no_counterions",
        "counterion_forcefield": None,
        "box_nm": [round(float(value), 6) for value in box],
        "polymer_atom_count": atom_count,
        "total_atom_count": atom_count,
        "source_gro_sha256_before_insertion": source_gro_hash,
        "source_topology_sha256_before_insertion": source_top_hash,
        "output_gro_sha256": source_gro_hash,
        "output_topology_sha256": source_top_hash,
        "reason": (
            "Neutral crosslinked topology requires no counterions; GRO and "
            "topology were validated and passed through unchanged."
        ),
    }
    _write_counterion_insertion_audit(package_dir, system, audit)
    return audit


def add_chloride_counterions(
    package_dir: Path,
    topology: dict[str, Any],
    *,
    system: str,
    count: int,
    source_gro_override: Path | None = None,
    output_prefix: str | None = None,
    seed: int = 5821,
    min_distance_nm: float = 0.35,
    pbc_dimensions: str = "xyz",
    required_resume_action: str | None = None,
    counterion_species: str = "CL",
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    top_success = bool(topology.get("success"))
    if not top_success:
        raise ValueError("Counterion insertion requires a successful topology gate")
    recorded_coordinates = Path(str(topology["coordinates"])).expanduser()
    if recorded_coordinates.is_absolute() and recorded_coordinates.is_file():
        topology_coordinates = recorded_coordinates.resolve()
    else:
        topology_coordinates = resolve_package_audit_path(
            package_dir,
            recorded_coordinates,
            fallback=(
                package_dir
                / "crosslinked_full_2d_raw"
                / "pdb2gmx_probe_current_resp"
                / recorded_coordinates.name
            ),
        )
    raw_dir = topology_coordinates.parents[1]
    source_gro = (
        source_gro_override.resolve()
        if source_gro_override
        else raw_dir / "conf.gro"
    )
    installed_top = raw_dir / "topol.top"
    counterion_species, counterion_model = _validate_counterion_contract(
        count=count,
        counterion_species=counterion_species,
        source_charge_e=topology.get("total_charge_e"),
    )
    if counterion_species == NO_COUNTERION_SPECIES:
        return _record_no_counterion_insertion(
            package_dir,
            topology,
            system=system,
            source_gro=source_gro,
            installed_top=installed_top,
            seed=seed,
            min_distance_nm=min_distance_nm,
            pbc_dimensions=pbc_dimensions,
        )
    ff_dir = _single_forcefield_dir(package_dir)
    normalized_path = package_dir / "normalized_chemical_input.json"
    normalized = read_json(normalized_path) if normalized_path.is_file() else {}
    academic_backend = normalized.get("force_field_backend")
    counterion_forcefield: dict[str, Any] | None = None
    if academic_backend in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        counterion_forcefield = ensure_boss51_counterion_forcefield(
            ff_dir,
            species=counterion_species,
            audit_path=package_dir
            / f"system{system}_counterion_forcefield_audit.json",
        )
    elif not (ff_dir / "ions.itp").is_file():
        raise FileNotFoundError(
            f"Counterion insertion requires an ions.itp in {ff_dir}"
        )
    prefix = output_prefix or f"system{system}"
    lines, atom_count, coords, box = _read_gro_coordinates(source_gro)
    existing_gro_count = _count_gro_resname(source_gro, counterion_species)
    existing_top_count = (
        _count_topology_molecules(installed_top, counterion_species)
        if installed_top.is_file()
        else 0
    )
    prior_audit_path = package_dir / f"system{system}_counterion_insertion_audit.json"
    prior_audit = read_json(prior_audit_path) if prior_audit_path.is_file() else {}
    covalent_top = raw_dir / f"{prefix}_covalent.top"
    if existing_top_count == 0 and installed_top.is_file():
        shutil.copy2(installed_top, covalent_top)
    source_top_value = prior_audit.get("source_topology")
    recorded_source_top = Path(
        str(source_top_value or topology["topology"])
    ).expanduser()
    if covalent_top.is_file():
        source_top = covalent_top
    elif recorded_source_top.is_absolute() and recorded_source_top.is_file():
        source_top = recorded_source_top.resolve()
    else:
        source_top = resolve_package_audit_path(
            package_dir,
            recorded_source_top,
            fallback=(
                raw_dir
                / "pdb2gmx_probe_current_resp"
                / Path(str(topology["topology"])).name
            ),
        )
    pre_insertion_centering: dict[str, Any] | None = None
    if pbc_dimensions == "xy" and not existing_gro_count and not existing_top_count:
        centered_source = source_gro.with_name(
            f".{source_gro.name}.pre_counterion_centered.tmp"
        )
        pre_insertion_centering = enforce_fixed_z_gro(
            source_gro,
            centered_source,
            target_height_nm=float(box[2]),
        )
        centered_source.replace(source_gro)
        pre_insertion_centering["output"] = str(source_gro)
        pre_insertion_centering["coordinates_sha256"] = _sha256_file(source_gro)
        write_json(
            package_dir / f"system{system}_pre_counterion_centering_audit.json",
            pre_insertion_centering,
        )
        lines, atom_count, coords, box = _read_gro_coordinates(source_gro)
    xlink_wall_audit = (
        audit_gro_residue_wall_margin(
            source_gro,
            residue_names=("XLK",),
            required_margin_nm=DRY2D_XLINK_PLACEMENT_MARGIN_A / 10.0,
            target_height_nm=float(box[2]),
        )
        if pbc_dimensions == "xy"
        else {
            "accepted": True,
            "policy": "not_applicable_periodic_3d_bulk",
            "pbc_dimensions": pbc_dimensions,
            "residue_names": ["XLK"],
            "required_margin_nm": 0.0,
            "violation_count": 0,
            "violations": [],
        }
    )
    xlink_wall_audit_path = (
        package_dir / f"system{system}_post_pdb2gmx_xlink_wall_audit.json"
    )
    write_json(xlink_wall_audit_path, xlink_wall_audit)
    if not xlink_wall_audit["accepted"]:
        raise RuntimeError(
            "post_pdb2gmx_xlink_wall_margin_failed: final XLK atoms cannot "
            "satisfy the endpoint-axis placement margin"
        )
    placement_seed = (seed + _system_seed_offset(system)) % (2**32)
    insertion_config = _counterion_insertion_config(
        system=system,
        count=count,
        placement_seed=placement_seed,
        min_distance_nm=min_distance_nm,
        pbc_dimensions=pbc_dimensions,
        box_nm=[float(value) for value in box],
        counterion_species=counterion_species,
    )
    insertion_config_sha256 = _canonical_payload_sha256(insertion_config)
    source_gro_sha256_before_insertion = _sha256_file(source_gro)
    source_topology_sha256_before_insertion = _sha256_file(source_top)
    if existing_gro_count or existing_top_count:
        existing = audit_existing_chloride_counterions(
            package_dir,
            topology,
            system=system,
            count=count,
            gro_path=source_gro,
            top_path=installed_top,
            phase="counterion_existing_state_audit",
            counterion_species=counterion_species,
        )
        if not existing["passed"]:
            insertion_label = (
                "chloride" if counterion_species == "CL" else counterion_species
            )
            raise ValueError(
                f"Refusing non-idempotent {insertion_label} insertion: existing GRO/topology "
                f"counts are {existing_gro_count}/{existing_top_count}, expected {count}/{count}"
            )
        wall_clearance = (
            audit_gro_wall_clearance(
                source_gro,
                required_clearance_nm=DRY2D_COUNTERION_PLACEMENT_MARGIN_NM,
                target_height_nm=float(box[2]),
                counterion_resnames=(counterion_species,),
            )
            if pbc_dimensions == "xy"
            else {
                "accepted": True,
                "pbc_dimensions": pbc_dimensions,
                "required_wall_clearance_nm": 0.0,
                "minimum_counterion_wall_distance_nm": None,
                "counterion_wall_clearance_passed": True,
                "z_sampling_interval_nm": [0.0, float(box[2])],
            }
        )
        accepted_config_sha256s = {insertion_config_sha256}
        if min_distance_nm == COUNTERION_CLEARANCE_ATTEMPTS_NM[0]:
            accepted_config_sha256s = {
                _canonical_payload_sha256(
                    _counterion_insertion_config(
                        system=system,
                        count=count,
                        placement_seed=(
                            seed
                            + 1000 * retry_index
                            + _system_seed_offset(system)
                        )
                        % (2**32),
                        min_distance_nm=retry_distance,
                        pbc_dimensions=pbc_dimensions,
                        box_nm=[float(value) for value in box],
                        counterion_species=counterion_species,
                    )
                )
                for retry_index, retry_distance in enumerate(
                    COUNTERION_CLEARANCE_ATTEMPTS_NM
                )
            }
        resume_assessment = evaluate_counterion_resume(
            prior_audit_path,
            current_gro=source_gro,
            current_topology=installed_top,
            source_topology=source_top,
            expected_count=count,
            expected_pbc_dimensions=pbc_dimensions,
            expected_policy_version=COUNTERION_INSERTION_POLICY_VERSION,
            expected_wall_policy_version=DRY2D_WALL_CLEARANCE_POLICY_VERSION,
            required_wall_clearance_nm=insertion_config[
                "required_wall_clearance_nm"
            ],
            fresh_wall_clearance_passed=bool(
                wall_clearance["counterion_wall_clearance_passed"]
            ),
            accepted_config_sha256s=accepted_config_sha256s,
            expected_counterion_species=counterion_species,
        )
        if resume_assessment["status"] == "migrated_valid":
            prior_audit = migrate_counterion_audit(
                prior_audit_path, resume_assessment
            )
        provenance_checks = {
            "prior_audit_present": prior_audit_path.is_file(),
            "prior_audit_passed": bool(prior_audit.get("passed")),
            "policy_version": prior_audit.get("counterion_insertion_policy_version")
            == COUNTERION_INSERTION_POLICY_VERSION,
            "wall_policy_version": prior_audit.get("wall_clearance_policy_version")
            == DRY2D_WALL_CLEARANCE_POLICY_VERSION,
            "config_sha256": bool(
                resume_assessment.get("checks", {}).get("config_sha256")
            ),
            "source_or_output_gro_path": bool(
                resume_assessment.get("checks", {}).get(
                    "source_or_output_gro_path"
                )
            ),
            "source_gro_lineage_present": bool(
                prior_audit.get("source_gro_sha256_before_insertion")
                or prior_audit.get("source_gro_lineage", {}).get(
                    "migration_verified"
                )
            ),
            "pre_insertion_centering": bool(
                isinstance(prior_audit.get("pre_insertion_centering"), dict)
                and prior_audit["pre_insertion_centering"].get("accepted")
            ),
            "source_topology_sha256": bool(
                prior_audit.get("source_topology_sha256_before_insertion")
                == source_topology_sha256_before_insertion
            ),
            "output_gro_sha256": prior_audit.get("output_gro_sha256")
            == _sha256_file(source_gro),
            "output_topology_sha256": prior_audit.get("output_topology_sha256")
            == _sha256_file(installed_top),
            "pbc_dimensions": prior_audit.get("pbc_dimensions") == pbc_dimensions,
            "required_wall_clearance_nm": prior_audit.get(
                "required_wall_clearance_nm"
            )
            == insertion_config["required_wall_clearance_nm"],
            "counterion_wall_clearance": bool(
                wall_clearance["counterion_wall_clearance_passed"]
            ),
        }
        stale_reasons = [
            key for key, passed in provenance_checks.items() if not passed
        ]
        if stale_reasons:
            if required_resume_action in {"reuse", "migrate_then_reuse"}:
                raise RuntimeError(
                    "accepted_resume_plan_runtime_mismatch: counterion stage "
                    "was planned for reuse but runtime validation failed: "
                    + ", ".join(stale_reasons)
                )
            deterministic_reinsertion_allowed = bool(
                pbc_dimensions == "xy"
                and existing_gro_count == count
                and existing_top_count == count
                and source_gro == raw_dir / "conf.gro"
                and installed_top.is_file()
            )
            stale_audit = {
                "created_at": utc_timestamp(),
                "phase": "stale_counterion_audit",
                "passed": False,
                "system": system,
                "reason": "Existing counterions cannot be reused safely.",
                "failures": stale_reasons,
                "provenance_checks": provenance_checks,
                "prior_audit": str(prior_audit_path),
                "current_coordinates": str(source_gro),
                "current_topology": str(installed_top),
                "wall_clearance": wall_clearance,
                "requested_insertion_config": insertion_config,
                "requested_insertion_config_sha256": insertion_config_sha256,
                "deterministic_reinsertion_allowed": (
                    deterministic_reinsertion_allowed
                ),
            }
            if deterministic_reinsertion_allowed:
                stale_audit["recovery"] = {
                    "gro": _remove_gro_resname_in_place(
                        source_gro, counterion_species
                    ),
                    "topology": _remove_topology_molecule_in_place(
                        installed_top, counterion_species
                    ),
                    "policy": (
                        "remove_stale_free_counterions_center_covalent_network_"
                        "and_reinsert_deterministically"
                    ),
                }
                if (
                    source_top != installed_top
                    and source_top.is_file()
                    and _count_topology_molecules(
                        source_top, counterion_species
                    ) > 0
                ):
                    stale_audit["recovery"]["source_topology"] = (
                        _remove_topology_molecule_in_place(
                            source_top, counterion_species
                        )
                    )
            write_json(
                package_dir / f"system{system}_stale_counterion_audit.json",
                stale_audit,
            )
            if deterministic_reinsertion_allowed:
                recovered = add_chloride_counterions(
                    package_dir,
                    topology,
                    system=system,
                    count=count,
                    source_gro_override=source_gro,
                    output_prefix=output_prefix,
                    seed=seed,
                    min_distance_nm=min_distance_nm,
                    pbc_dimensions=pbc_dimensions,
                    counterion_species=counterion_species,
                )
                recovered["stale_counterion_audit_recovered"] = True
                recovered["stale_counterion_audit_path"] = str(
                    package_dir / f"system{system}_stale_counterion_audit.json"
                )
                recovered["stale_counterion_recovery"] = stale_audit["recovery"]
                _write_counterion_insertion_audit(
                    package_dir, system, recovered
                )
                return recovered
            raise ValueError(
                "stale_counterion_audit: existing "
                f"{counterion_species} coordinates lack matching "
                "wall-clearance/config/hash provenance: "
                + ", ".join(stale_reasons)
            )
        effective_insertion_config = prior_audit.get("insertion_config") or insertion_config
        effective_config_sha256 = prior_audit.get(
            "insertion_config_sha256"
        ) or insertion_config_sha256
        audit = {
            **existing,
            "phase": "dry2d_counterion_insertion",
            "reused_existing_counterions": True,
            "source_gro": str(source_gro),
            "output_gro": str(source_gro),
            "source_topology": str(installed_top),
            "output_topology": str(installed_top),
            "counterion_count": count,
            "expected_neutral_charge_e": float(existing["effective_total_charge_e"]),
            "reason": (
                f"Existing audited {counterion_species} population was reused "
                "without reinsertion."
            ),
            "counterion": counterion_species,
            "counterion_forcefield": counterion_forcefield,
            "counterion_insertion_policy_version": COUNTERION_INSERTION_POLICY_VERSION,
            "wall_clearance_policy_version": DRY2D_WALL_CLEARANCE_POLICY_VERSION,
            "pbc_dimensions": pbc_dimensions,
            "required_wall_clearance_nm": insertion_config[
                "required_wall_clearance_nm"
            ],
            "minimum_counterion_wall_distance_nm": wall_clearance[
                "minimum_counterion_wall_distance_nm"
            ],
            "counterion_wall_clearance_passed": wall_clearance[
                "counterion_wall_clearance_passed"
            ],
            "z_sampling_interval_nm": insertion_config["z_sampling_interval_nm"],
            "pre_insertion_centering": prior_audit.get(
                "pre_insertion_centering"
            ),
            "post_pdb2gmx_xlink_wall_audit": xlink_wall_audit,
            "post_pdb2gmx_xlink_wall_audit_path": str(xlink_wall_audit_path),
            "insertion_config": effective_insertion_config,
            "insertion_config_sha256": effective_config_sha256,
            "output_gro_sha256": _sha256_file(source_gro),
            "output_topology_sha256": _sha256_file(installed_top),
            "reuse_provenance_validation": provenance_checks,
            "resume_assessment": resume_assessment,
            "resume_status": resume_assessment["status"],
        }
        for key in (
            "placement_seed",
            "minimum_requested_distance_nm",
            "clearance_pbc_dimensions",
            "placement_trials",
            "box_nm",
            "polymer_atom_count",
            "total_atom_count",
        ):
            if prior_audit.get(key) is not None:
                audit[key] = prior_audit[key]
        _write_counterion_insertion_audit(package_dir, system, audit)
        return audit
    if required_resume_action in {"reuse", "migrate_then_reuse"}:
        raise RuntimeError(
            "accepted_resume_plan_runtime_mismatch: counterion stage was planned "
            "for reuse but no complete existing counterion population was found"
        )
    rng = np.random.default_rng(placement_seed)
    placed: list[np.ndarray] = []
    trials = 0
    max_trials = 250000
    min_dist_sq = min_distance_nm * min_distance_nm
    periodic_axes = tuple("xyz".index(axis) for axis in pbc_dimensions)
    coordinate_tree = None
    placement_distance_index = "vectorized_minimum_image"
    if coords.size and pbc_dimensions == "xyz":
        coordinate_tree = cKDTree(np.mod(coords, box), boxsize=box)
        placement_distance_index = "scipy_ckdtree_periodic_xyz"
    while len(placed) < count and trials < max_trials:
        trials += 1
        point = rng.random(3) * box
        if pbc_dimensions == "xy":
            z_low, z_high = insertion_config["z_sampling_interval_nm"]
            if z_high <= z_low:
                raise ValueError(
                    "target_box_infeasible: dry2d wall clearances leave no "
                    "counterion sampling interval"
                )
            point[2] = float(z_low) + rng.random() * (float(z_high) - float(z_low))
        if coordinate_tree is not None:
            nearest_distance, _nearest_index = coordinate_tree.query(point, k=1)
            if float(nearest_distance) ** 2 < min_dist_sq:
                continue
        elif coords.size:
            delta = coords - point
            for axis in periodic_axes:
                delta[:, axis] -= np.round(delta[:, axis] / box[axis]) * box[axis]
            if float(np.min(np.sum(delta * delta, axis=1))) < min_dist_sq:
                continue
        if placed:
            placed_arr = np.array(placed)
            delta = placed_arr - point
            for axis in periodic_axes:
                delta[:, axis] -= np.round(delta[:, axis] / box[axis]) * box[axis]
            if float(np.min(np.sum(delta * delta, axis=1))) < min_dist_sq:
                continue
        placed.append(point)
    if len(placed) != count:
        raise RuntimeError(
            f"Could only place {len(placed)} of {count} {counterion_species} ions"
        )

    output_gro = raw_dir / f"{prefix}_{counterion_species}{count}.gro"
    output_top = raw_dir / f"{prefix}_{counterion_species}{count}.top"
    body = lines[2 : 2 + atom_count]
    last_resid = 0
    for line in body:
        try:
            last_resid = max(last_resid, int(line[:5]))
        except ValueError:
            continue
    for index, xyz in enumerate(placed, start=1):
        body.append(
            _gro_atom_line(
                last_resid + index,
                counterion_species,
                counterion_species,
                atom_count + index,
                xyz,
            )
        )
    output_gro.write_text(
        "\n".join([lines[0], str(atom_count + count), *body, lines[-1]]) + "\n",
        encoding="utf-8",
    )

    top_lines = source_top.read_text(encoding="utf-8").splitlines()
    bundled_ff_dir = raw_dir / ff_dir.name
    bundled_ff_dir.mkdir(parents=True, exist_ok=True)
    _publish_file_if_changed(ff_dir / "ions.itp", bundled_ff_dir / "ions.itp")
    ions_include = f'#include "{ff_dir.name}/ions.itp"'
    if not any("ions.itp" in line for line in top_lines):
        forcefield_include_indices = [
            index
            for index, line in enumerate(top_lines)
            if line.strip().startswith("#include") and "forcefield.itp" in line
        ]
        insert_include_at = (
            forcefield_include_indices[-1] + 1 if forcefield_include_indices else 0
        )
        top_lines.insert(insert_include_at, ions_include)
    molecules_index = None
    for index, line in enumerate(top_lines):
        if line.strip().lower() == "[ molecules ]":
            molecules_index = index
    if molecules_index is None:
        raise ValueError(f"No [ molecules ] section found in {source_top}")
    insert_at = len(top_lines)
    while insert_at > molecules_index + 1 and not top_lines[insert_at - 1].strip():
        insert_at -= 1
    top_lines.insert(insert_at, f"{counterion_species:<18s} {count}")
    output_top.write_text("\n".join(top_lines) + "\n", encoding="utf-8")
    shutil.copy2(output_gro, raw_dir / "conf.gro")
    shutil.copy2(output_top, raw_dir / "topol.top")

    wall_clearance = (
        audit_gro_wall_clearance(
            raw_dir / "conf.gro",
            required_clearance_nm=DRY2D_COUNTERION_PLACEMENT_MARGIN_NM,
            target_height_nm=float(box[2]),
            counterion_resnames=(counterion_species,),
        )
        if pbc_dimensions == "xy"
        else {
            "accepted": True,
            "pbc_dimensions": pbc_dimensions,
            "required_wall_clearance_nm": 0.0,
            "minimum_counterion_wall_distance_nm": None,
            "counterion_wall_clearance_passed": True,
            "z_sampling_interval_nm": [0.0, float(box[2])],
        }
    )
    if not wall_clearance["counterion_wall_clearance_passed"]:
        raise RuntimeError(
            "Counterion insertion violated the dry2d wall-clearance contract"
        )

    audit = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_counterion_insertion",
        "system": system,
        "passed": True,
        "source_gro": str(source_gro),
        "output_gro": str(output_gro),
        "source_topology": str(source_top),
        "output_topology": str(output_top),
        "counterion": counterion_species,
        "counterion_count": count,
        "counterion_charge_e": counterion_model["charge"],
        "source_topology_charge_e": topology.get("total_charge_e"),
        "expected_neutral_charge_e": (
            float(topology["total_charge_e"])
            + count * float(counterion_model["charge"])
            if topology.get("total_charge_e") is not None
            else None
        ),
        "placement_seed": placement_seed,
        "minimum_requested_distance_nm": min_distance_nm,
        "clearance_pbc_dimensions": pbc_dimensions,
        "pbc_dimensions": pbc_dimensions,
        "counterion_insertion_policy_version": COUNTERION_INSERTION_POLICY_VERSION,
        "wall_clearance_policy_version": DRY2D_WALL_CLEARANCE_POLICY_VERSION,
        "required_wall_clearance_nm": insertion_config[
            "required_wall_clearance_nm"
        ],
        "minimum_counterion_wall_distance_nm": wall_clearance[
            "minimum_counterion_wall_distance_nm"
        ],
        "counterion_wall_clearance_passed": wall_clearance[
            "counterion_wall_clearance_passed"
        ],
        "z_sampling_interval_nm": insertion_config["z_sampling_interval_nm"],
        "wall_clearance_audit": wall_clearance,
        "pre_insertion_centering": pre_insertion_centering,
        "post_pdb2gmx_xlink_wall_audit": xlink_wall_audit,
        "post_pdb2gmx_xlink_wall_audit_path": str(xlink_wall_audit_path),
        "insertion_config": insertion_config,
        "insertion_config_sha256": insertion_config_sha256,
        "placement_trials": trials,
        "placement_distance_index": placement_distance_index,
        "counterion_forcefield": counterion_forcefield,
        "box_nm": [round(float(value), 6) for value in box],
        "polymer_atom_count": atom_count,
        "total_atom_count": atom_count + count,
        "source_gro_sha256_before_insertion": source_gro_sha256_before_insertion,
        "source_topology_sha256_before_insertion": (
            source_topology_sha256_before_insertion
        ),
        "output_gro_sha256": _sha256_file(raw_dir / "conf.gro"),
        "output_topology_sha256": _sha256_file(raw_dir / "topol.top"),
        "reason": (
            f"Inserted {count} {counterion_species} counterions from the audited target-system "
            "charge-neutralization contract."
        ),
    }
    installed = audit_existing_chloride_counterions(
        package_dir,
        topology,
        system=system,
        count=count,
        gro_path=raw_dir / "conf.gro",
        top_path=raw_dir / "topol.top",
        phase="counterion_post_insertion_audit",
        counterion_species=counterion_species,
    )
    audit["passed"] = bool(audit["passed"] and installed["passed"])
    audit["post_insertion_validation"] = installed
    _write_counterion_insertion_audit(package_dir, system, audit)
    return audit


BULK3D_RING_PLANARITY_WARNING_A = 0.25
BULK3D_RING_PLANARITY_FAILURE_A = 0.40


def _ring_planarity_qc_kwargs(pbc_dimensions: str) -> dict[str, float]:
    if pbc_dimensions != "xyz":
        return {}
    return {
        "ring_planarity_warning_a": BULK3D_RING_PLANARITY_WARNING_A,
        "ring_planarity_failure_a": BULK3D_RING_PLANARITY_FAILURE_A,
    }


def add_chloride_counterions_with_retries(
    package_dir: Path,
    topology: dict[str, Any],
    *,
    system: str,
    count: int,
    source_gro_override: Path | None = None,
    output_prefix: str | None = None,
    seed: int = 5821,
    pbc_dimensions: str = "xyz",
    required_resume_action: str | None = None,
    counterion_species: str = "CL",
) -> dict[str, Any]:
    """Reuse the fixed-clearance retry policy validated by the v5 workflow."""

    attempts: list[dict[str, Any]] = []
    counterions: dict[str, Any] = {}
    if int(count) == 0:
        counterions = add_chloride_counterions(
            package_dir,
            topology,
            system=system,
            count=count,
            source_gro_override=source_gro_override,
            output_prefix=output_prefix,
            seed=seed,
            min_distance_nm=COUNTERION_CLEARANCE_ATTEMPTS_NM[0],
            pbc_dimensions=pbc_dimensions,
            required_resume_action=required_resume_action,
            counterion_species=counterion_species,
        )
        attempts.append(
            {
                "attempt": "not_applicable",
                "minimum_distance_nm": None,
                "success": True,
                "placement_trials": 0,
                "reason": "neutral_network_requires_no_counterions",
            }
        )
    for attempt_index, minimum_distance_nm in enumerate(
        () if int(count) == 0 else COUNTERION_CLEARANCE_ATTEMPTS_NM
    ):
        try:
            counterions = add_chloride_counterions(
                package_dir,
                topology,
                system=system,
                count=count,
                source_gro_override=source_gro_override,
                output_prefix=output_prefix,
                seed=seed + 1000 * attempt_index,
                min_distance_nm=minimum_distance_nm,
                pbc_dimensions=pbc_dimensions,
                required_resume_action=required_resume_action,
                counterion_species=counterion_species,
            )
            if counterions.get("reused_existing_counterions"):
                attempts.append(
                    {
                        "attempt": "reuse",
                        "minimum_distance_nm": counterions.get(
                            "minimum_requested_distance_nm"
                        ),
                        "success": True,
                        "placement_trials": counterions.get("placement_trials"),
                    }
                )
            else:
                attempts.append(
                    {
                        "attempt": attempt_index + 1,
                        "minimum_distance_nm": minimum_distance_nm,
                        "success": True,
                        "placement_trials": counterions.get("placement_trials"),
                    }
                )
            break
        except RuntimeError as exc:
            if "accepted_resume_plan_runtime_mismatch" in str(exc):
                raise
            attempts.append(
                {
                    "attempt": attempt_index + 1,
                    "minimum_distance_nm": minimum_distance_nm,
                    "success": False,
                    "reason": str(exc),
                }
            )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_counterion_insertion_attempts",
        "system": system,
        "passed": bool(counterions.get("passed")),
        "policy": (
            "neutral_no_counterion_passthrough"
            if int(count) == 0
            else "fixed_clearance_retry_from_validated_v5_workflow"
        ),
        "attempts_nm": (
            [] if int(count) == 0 else list(COUNTERION_CLEARANCE_ATTEMPTS_NM)
        ),
        "attempts": attempts,
    }
    audit_path = package_dir / f"system{system}_counterion_insertion_attempts.json"
    write_json(audit_path, audit)
    if not counterions.get("passed"):
        raise RuntimeError(
            f"All {counterion_species} insertion attempts failed: {attempts}"
        )
    counterions["retry_audit"] = str(audit_path)
    return counterions


def run_pre_relaxation_qc(
    package_dir: Path,
    topology: dict[str, Any],
    *,
    jobs: int = 32,
    pbc_dimensions: str = "xy",
) -> dict[str, Any]:
    from .pe_aromatic_cleanup import _qc
    from .membrane_geometry_qc import run_membrane_visual_geometry_qc

    raw_dir = Path(topology["coordinates"]).resolve().parents[1]
    qc = _qc(raw_dir, "conf.gro", "pre_relaxation", jobs)
    membrane_qc = run_membrane_visual_geometry_qc(
        raw_dir,
        gro="conf.gro",
        top="topol.top",
        prefix="pre_relaxation_membrane_visual_geometry_qc",
        pbc_dimensions=pbc_dimensions,
        **_ring_planarity_qc_kwargs(pbc_dimensions),
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": (
            "periodic_3d_bulk_pre_relaxation_qc"
            if pbc_dimensions == "xyz"
            else "dry2d_pre_relaxation_qc"
        ),
        "pbc_dimensions": pbc_dimensions,
        "executed": True,
        "accepted": bool(qc.get("accepted_geometry"))
        and bool(membrane_qc.get("accepted_membrane_geometry")),
        "workdir": str(raw_dir),
        "qc": qc,
        "membrane_visual_geometry_qc": membrane_qc,
    }
    write_json(package_dir / "pre_relaxation_qc.json", audit)
    return audit


def run_counterion_final_validation(
    package_dir: Path,
    topology: dict[str, Any],
    *,
    system: str,
    count: int,
    gmx_executable: str = "gmx",
    jobs: int = 32,
    ntomp: int = 8,
    pbc_dimensions: str = "xy",
    source_gro_override: Path | None = None,
    source_topology_override: Path | None = None,
    counterion_species: str = "CL",
) -> dict[str, Any]:
    counterion_species, _counterion_model = _validate_counterion_contract(
        count=count,
        counterion_species=counterion_species,
        source_charge_e=topology.get("total_charge_e"),
    )
    from .pe_aromatic_cleanup import _qc, _run_lbfgs
    from .copolymer_cleanup import _fixed_z_em_mdp
    from .membrane_geometry_qc import run_membrane_visual_geometry_qc
    from .topology import audit_network_connectivity

    if (source_gro_override is None) != (source_topology_override is None):
        raise ValueError(
            "Counterion final validation requires structure and topology "
            "overrides as one provenance pair."
        )
    if source_gro_override is not None and source_topology_override is not None:
        source_gro = source_gro_override.resolve()
        installed_top = source_topology_override.resolve()
        if source_gro.parent != installed_top.parent:
            raise ValueError(
                "Counterion final validation requires the cleanup terminal "
                "structure and topology to share one staged workspace."
            )
        raw_dir = installed_top.parent
        validation_input_source = "cleanup_profile_terminal"
    else:
        raw_dir = Path(topology["coordinates"]).resolve().parents[1]
        cleanup_audit = read_json(package_dir / "cleanup_loop_audit.json")
        cleanup_gro_name = cleanup_audit.get("final_em_gro")
        if cleanup_gro_name and (raw_dir / cleanup_gro_name).is_file():
            source_gro = raw_dir / cleanup_gro_name
        else:
            cleanup_final = read_json(package_dir / "final_qc.json")
            source_gro = Path(cleanup_final["final_structure"]).resolve()
        installed_top = raw_dir / "topol.top"
        validation_input_source = "legacy_raw_build_workspace"
    if not source_gro.is_file():
        raise FileNotFoundError(source_gro)
    if not installed_top.is_file():
        raise FileNotFoundError(installed_top)
    counterions = audit_existing_chloride_counterions(
        package_dir,
        topology,
        system=system,
        count=count,
        gro_path=source_gro,
        top_path=installed_top,
        phase="counterion_post_cleanup_audit",
        counterion_species=counterion_species,
    )
    if counterion_species == NO_COUNTERION_SPECIES:
        network_connectivity = audit_network_connectivity(
            installed_top,
            source_gro,
            excluded_resnames=(),
            crosslinker_resname="XLK",
            expected_crosslinker_external_bonds=2,
            expected_component_count=1,
        )
        covalent_final_path = package_dir / "final_qc.json"
        covalent_final = (
            read_json(covalent_final_path) if covalent_final_path.is_file() else {}
        )
        accepted = bool(
            counterions.get("passed")
            and covalent_final.get("accepted")
            and network_connectivity.get("accepted")
        )
        final_em = {
            "executed": False,
            "skipped": True,
            "reason": (
                "No ion-specific final EM is required for a neutral network; "
                "the accepted cleanup terminal already passed the original-force-field EM."
            ),
            "cleanup_final_qc": str(covalent_final_path),
        }
        acceptance = {
            "missing_params": covalent_final.get("missing_params"),
            "bond_fail_count": covalent_final.get("bond_fail_count"),
            "piercing_count": covalent_final.get("piercing_count"),
            "angle_missing_params": covalent_final.get("angle_missing_params"),
            "angle_fail_count": covalent_final.get("angle_fail_count"),
            "planarity_failure_count": covalent_final.get(
                "planarity_failure_count"
            ),
            "Fmax": covalent_final.get("Fmax"),
            "Fmax_limit": covalent_final.get("Fmax_limit", 500.0),
            "network_component_count": network_connectivity.get(
                "component_count"
            ),
            "network_connectivity_accepted": network_connectivity.get(
                "accepted"
            ),
        }
        audit_path = package_dir / "neutral_final_validation_audit.json"
        audit = {
            "created_at": utc_timestamp(),
            "phase": (
                "periodic_3d_bulk_no_counterion_final_validation"
                if pbc_dimensions == "xyz"
                else "dry2d_no_counterion_final_validation"
            ),
            "pbc_dimensions": pbc_dimensions,
            "system": system,
            "accepted": accepted,
            "counterions": counterions,
            "validation_input_source": validation_input_source,
            "validation_input_structure": str(source_gro),
            "validation_input_structure_sha256": _sha256_file(source_gro),
            "validation_input_topology": str(installed_top),
            "validation_input_topology_sha256": _sha256_file(installed_top),
            "covalent_cleanup_final_qc": str(covalent_final_path),
            "workdir": str(raw_dir),
            "final_gro": str(source_gro),
            "final_topology": str(installed_top),
            "final_em": final_em,
            "final_qc": covalent_final,
            "network_connectivity": network_connectivity,
            "acceptance": acceptance,
        }
        write_json(audit_path, audit)
        write_json(
            covalent_final_path,
            {
                **covalent_final,
                "accepted": accepted,
                "final_structure": str(source_gro),
                "final_topology": str(installed_top),
                "counterions": {
                    "counterion": NO_COUNTERION_SPECIES,
                    "count": 0,
                    "expected_neutral_charge_e": counterions.get(
                        "effective_total_charge_e"
                    ),
                },
                "counterion_validation_audit": str(audit_path),
            },
        )
        return audit
    if counterions["passed"]:
        if source_gro.resolve() != (raw_dir / "conf.gro").resolve():
            shutil.copy2(source_gro, raw_dir / "conf.gro")
        final_em_gro, final_em = _run_lbfgs(
            raw_dir,
            "conf.gro",
            f"neutral_final_lbfgs_{counterion_species}{count}",
            gmx_executable,
            ntomp,
            True,
            mdp_text=(
                _fixed_z_em_mdp(integrator="l-bfgs")
                if pbc_dimensions == "xy"
                else None
            ),
        )
    else:
        final_em_gro = f"neutral_final_lbfgs_{counterion_species}{count}.gro"
        final_em = {
            "lbfgs_ok": False,
            "maximum_force": None,
            "blocked": True,
            "reason": (
                f"Expected pre-cleanup {counterion_species} population was not "
                "preserved through cleanup."
            ),
        }
    final_qc = _qc(
        raw_dir,
        final_em_gro,
        f"neutral_final_{counterion_species}{count}_qc",
        jobs,
    ) if (raw_dir / final_em_gro).is_file() else {}
    membrane_qc = (
        run_membrane_visual_geometry_qc(
            raw_dir,
            gro=final_em_gro,
            top="topol.top",
            prefix=(
                f"neutral_final_{counterion_species}{count}_"
                "membrane_visual_geometry_qc"
            ),
            pbc_dimensions=pbc_dimensions,
            **_ring_planarity_qc_kwargs(pbc_dimensions),
        )
        if (raw_dir / final_em_gro).is_file()
        else {}
    )
    network_connectivity = (
        audit_network_connectivity(
            installed_top,
            raw_dir / final_em_gro,
            excluded_resnames=(counterion_species,),
            crosslinker_resname="XLK",
            expected_crosslinker_external_bonds=2,
            expected_component_count=1,
        )
        if (raw_dir / final_em_gro).is_file()
        else {"accepted": False, "blocker": "final_structure_missing"}
    )
    final_bond = final_qc.get("bond", {})
    final_detect = final_qc.get("detect", {})
    final_angle = final_qc.get("angle", {})
    final_planarity = final_qc.get("planarity", {})
    accepted = (
        bool(counterions.get("passed"))
        and bool(final_em.get("lbfgs_ok"))
        and final_em.get("maximum_force") is not None
        and float(final_em["maximum_force"]) < 500.0
        and int(final_bond.get("missing_param_count", -1)) == 0
        and int(final_bond.get("fail_count", -1)) == 0
        and int(final_detect.get("piercing_count", -1)) == 0
        and int(final_angle.get("missing_params", -1)) == 0
        and int(final_angle.get("fail_count", -1)) == 0
        and bool(membrane_qc.get("accepted_membrane_geometry"))
        and bool(network_connectivity.get("accepted"))
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": (
            "periodic_3d_bulk_counterion_neutral_final_validation"
            if pbc_dimensions == "xyz"
            else "dry2d_counterion_neutral_final_validation"
        ),
        "pbc_dimensions": pbc_dimensions,
        "system": system,
        "accepted": accepted,
        "counterions": counterions,
        "validation_input_source": validation_input_source,
        "validation_input_structure": str(source_gro),
        "validation_input_topology": str(installed_top),
        "covalent_cleanup_final_qc": str(package_dir / "final_qc.json"),
        "workdir": str(raw_dir),
        "final_gro": str(raw_dir / final_em_gro),
        "final_topology": str(raw_dir / "topol.top"),
        "final_em": final_em,
        "final_qc": final_qc,
        "membrane_visual_geometry_qc": membrane_qc,
        "network_connectivity": network_connectivity,
        "acceptance": {
            "missing_params": final_bond.get("missing_param_count"),
            "bond_fail_count": final_bond.get("fail_count"),
            "piercing_count": final_detect.get("piercing_count"),
            "angle_missing_params": final_angle.get("missing_params"),
            "angle_fail_count": final_angle.get("fail_count"),
            "planarity_failure_count": final_planarity.get("failure_count"),
            "membrane_z_crossing_bond_count": membrane_qc.get("z_crossing_bond_count"),
            "membrane_out_of_box_atom_count": membrane_qc.get("out_of_box_atom_count"),
            "membrane_periodic_out_of_primary_cell_atom_count": membrane_qc.get(
                "periodic_out_of_primary_cell_atom_count"
            ),
            "membrane_nonperiodic_out_of_box_atom_count": membrane_qc.get(
                "nonperiodic_out_of_box_atom_count"
            ),
            "membrane_ring_planarity_fail_count": membrane_qc.get("ring_planarity_fail_count"),
            "membrane_visual_cross_box_bond_count": membrane_qc.get("visual_cross_box_bond_count"),
            "Fmax": final_em.get("maximum_force"),
            "Fmax_limit": 500.0,
            "network_component_count": network_connectivity.get("component_count"),
            "network_connectivity_accepted": network_connectivity.get("accepted"),
        },
    }
    write_json(package_dir / "neutral_final_validation_audit.json", audit)
    write_json(
        package_dir / "final_qc.json",
        {
            "created_at": utc_timestamp(),
            "accepted": accepted,
            "final_structure": str(raw_dir / final_em_gro),
            "final_topology": str(raw_dir / "topol.top"),
            "counterions": {
                "counterion": counterion_species,
                "count": count,
                "expected_neutral_charge_e": counterions.get("effective_total_charge_e"),
            },
            **audit["acceptance"],
            "lbfgs_ok": final_em.get("lbfgs_ok"),
            "gpu_requested": final_em.get("gpu_requested"),
            "gpu_used": final_em.get("gpu_used"),
            "audit": str(package_dir / "neutral_final_validation_audit.json"),
        },
    )
    return audit


def _materialize_package_topology_bundle(
    source_topology: Path,
    target_topology: Path,
    forcefield_dir: Path,
    *,
    audit_path: Path,
    stage: str,
) -> dict[str, Any]:
    """Publish a self-contained topology bundle from package-managed inputs."""

    # Historical topologies may still include ``10Q5.ff`` even when the
    # package-qualified force-field directory has another name.  Supply a
    # short-lived resolver alias so the bundle materializer can copy the
    # dependency as ordinary files instead of leaving a runtime symlink.
    with tempfile.TemporaryDirectory(
        prefix="crosspargen_formal_topology_resolver_"
    ) as resolver_dir:
        resolver_root = Path(resolver_dir)
        (resolver_root / "10Q5.ff").symlink_to(
            forcefield_dir.resolve(), target_is_directory=True
        )
        return materialize_topology_bundle(
            source_topology,
            target_topology,
            resolver_roots=[forcefield_dir.parent, resolver_root],
            audit_path=audit_path,
            stage=stage,
        )


def _stage_formal_annealing_topology_bundle(
    source_topology: Path,
    workdir: Path,
    forcefield_dir: Path,
) -> dict[str, Any]:
    """Materialize the complete local include closure for formal annealing."""

    return _materialize_package_topology_bundle(
        source_topology,
        workdir / "topol.top",
        forcefield_dir,
        audit_path=workdir / "topology_bundle_staging_audit.json",
        stage="formal_annealing_topology_bundle_staging",
    )


def run_formal_post_crosslink_annealing(
    package_dir: Path,
    *,
    system: str,
    chains: int = 10,
    gmx_executable: str = "gmx",
    jobs: int = 32,
    ntomp: int = 8,
    request_gpu: bool = True,
    execute: bool = False,
) -> tuple[dict[str, Any], dict[str, Any]]:
    from .pe_aromatic_cleanup import _qc
    from .membrane_geometry_qc import (
        run_membrane_visual_geometry_qc,
        write_xy_unwrapped_gro_for_visualization,
    )

    package_dir = package_dir.resolve()
    final_qc_path = package_dir / "final_qc.json"
    if not final_qc_path.is_file():
        audit = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_formal_post_crosslink_annealing",
            "executed": False,
            "accepted": False,
            "required": True,
            "blocked": True,
            "blocker": "final_qc.json is missing; no clean neutralized input for formal annealing.",
        }
        write_json(package_dir / "formal_annealing_audit.json", audit)
        post_qc = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_post_annealing_qc",
            "executed": False,
            "accepted": False,
            "required": True,
            "reason_not_executed": audit["blocker"],
        }
        write_json(package_dir / "post_annealing_dry_qc.json", post_qc)
        return audit, post_qc

    final_qc = read_json(final_qc_path)
    workdir = package_dir / "formal_annealing"
    schedule = {
        "gromacs_ntmpi": 1,
        "gromacs_ntomp": ntomp,
        "dt_ps": 0.001,
        "nsteps": 11000000,
        "total_time_ns": 11.0,
        "annealing_time_ps": [0, 2000, 3000, 5000, 6000, 8000, 9000, 11000],
        "annealing_temp_K": [300, 1500, 1500, 300, 300, 1500, 1500, 300],
    }
    source_gro_value = final_qc.get("final_structure")
    source_top_value = final_qc.get("final_topology")
    source_gro = Path(str(source_gro_value)).resolve() if source_gro_value else None
    source_top = Path(str(source_top_value)).resolve() if source_top_value else None
    existing_audit_path = package_dir / "formal_annealing_audit.json"
    existing_post_qc_path = package_dir / "post_annealing_dry_qc.json"
    existing_audit: dict[str, Any] = {}
    existing_post_qc: dict[str, Any] = {}
    if existing_audit_path.is_file() and existing_post_qc_path.is_file():
        existing_audit = read_json(existing_audit_path)
        existing_post_qc = read_json(existing_post_qc_path)
        required_paths = [
            Path(str(existing_post_qc.get("final_structure", ""))),
            Path(str(existing_post_qc.get("final_topology", ""))),
            Path(str(existing_post_qc.get("dry_qc_scores", ""))),
        ]
        existing_uniformity_audit = workdir / "post_annealing_uniformity_qc_audit.json"
        existing_uniformity_validation = validate_uniformity_qc_provenance(
            existing_uniformity_audit,
            gro=workdir / "formal_post_em.gro",
            output=workdir / "post_annealing_candidate_scores.tsv",
            xlink_summary=(
                workdir / "xlink_balance_summary.csv"
                if (workdir / "xlink_balance_summary.csv").is_file()
                else None
            ),
            crosslinker_resname="XLK",
            num_chains=chains,
        )
        recorded_input_hashes = existing_audit.get("input_sha256", {})
        current_input_hashes = {
            "structure": _sha256(source_gro) if source_gro and source_gro.is_file() else None,
            "topology": _sha256(source_top) if source_top and source_top.is_file() else None,
            "topology_semantic": (
                topology_semantic_sha256(source_top)
                if source_top and source_top.is_file()
                else None
            ),
        }
        input_paths_match = bool(
            source_gro
            and source_top
            and Path(str(existing_audit.get("input_structure", ""))).resolve()
            == source_gro
            and Path(str(existing_audit.get("input_topology", ""))).resolve()
            == source_top
        )
        hashes_match = bool(
            not recorded_input_hashes
            or (
                recorded_input_hashes.get("structure")
                == current_input_hashes["structure"]
                and (
                    recorded_input_hashes.get("topology")
                    == current_input_hashes["topology"]
                    or recorded_input_hashes.get("topology_semantic")
                    == current_input_hashes["topology_semantic"]
                )
            )
        )
        if (
            existing_audit.get("accepted")
            and existing_post_qc.get("accepted")
            and final_qc.get("accepted")
            and input_paths_match
            and hashes_match
            and all(path.is_file() for path in required_paths)
            and existing_uniformity_validation.get("accepted")
        ):
            reused_audit = {
                **existing_audit,
                "input_sha256": current_input_hashes,
                "resume_status": (
                    "valid" if recorded_input_hashes else "migrated_valid"
                ),
                "reused_existing_completed_stage": True,
                "reused_existing_audit": str(existing_audit_path),
                "uniformity_qc_provenance_validation": existing_uniformity_validation,
            }
            reused_post_qc = {
                **existing_post_qc,
                "reused_existing_completed_stage": True,
                "reused_existing_audit": str(existing_post_qc_path),
            }
            write_json(existing_audit_path, reused_audit)
            write_json(existing_post_qc_path, reused_post_qc)
            return reused_audit, reused_post_qc

    if not execute:
        workdir.mkdir(parents=True, exist_ok=True)
        _write_formal_em_mdp(workdir / "formal_em.mdp")
        _write_formal_annealing_mdp(workdir / "formal_annealing.mdp")
        audit = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_formal_post_crosslink_annealing",
            "executed": False,
            "accepted": False,
            "required": True,
            **schedule,
            "workdir": str(workdir),
            "reason_not_executed": "Formal annealing execution flag was not enabled.",
            "mdp_files": {
                "em": str(workdir / "formal_em.mdp"),
                "annealing": str(workdir / "formal_annealing.mdp"),
            },
        }
        write_json(package_dir / "formal_annealing_audit.json", audit)
        post_qc = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_post_annealing_qc",
            "executed": False,
            "accepted": False,
            "required": True,
            "reason_not_executed": "Formal annealing was not executed.",
        }
        write_json(package_dir / "post_annealing_dry_qc.json", post_qc)
        return audit, post_qc

    if not final_qc.get("accepted"):
        audit = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_formal_post_crosslink_annealing",
            "executed": False,
            "accepted": False,
            "required": True,
            "blocked": True,
            **schedule,
            "workdir": str(workdir),
            "blocker": "final_qc.json is not accepted; refusing formal annealing.",
            "final_qc": str(final_qc_path),
        }
        write_json(package_dir / "formal_annealing_audit.json", audit)
        post_qc = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_post_annealing_qc",
            "executed": False,
            "accepted": False,
            "required": True,
            "reason_not_executed": audit["blocker"],
        }
        write_json(package_dir / "post_annealing_dry_qc.json", post_qc)
        return audit, post_qc

    assert source_gro is not None and source_top is not None
    if not source_gro.is_file() or not source_top.is_file():
        raise FileNotFoundError(f"Formal annealing input missing: {source_gro} {source_top}")
    dynamics_resume = assess_formal_annealing_dynamics(package_dir)
    reuse_completed_dynamics = bool(dynamics_resume.get("accepted"))
    xlink_summary = package_dir / "xlink_balance_summary.csv"
    if reuse_completed_dynamics:
        pre_em = {
            **dynamics_resume["pre_em"],
            "reused_existing_completed_stage": True,
        }
        annealing = {
            **dynamics_resume["annealing"],
            "reused_existing_completed_stage": True,
            "mdrun_invocations_current_run": 0,
        }
        post_em = {
            **dynamics_resume["post_em"],
            "reused_existing_completed_stage": True,
        }
        topology_bundle_staging = existing_audit.get("topology_bundle_staging", {})
        wall_atomtype_overlay = existing_audit.get("wall_atomtype_overlay", {})
        workdir.mkdir(parents=True, exist_ok=True)
    else:
        workdir.mkdir(parents=True, exist_ok=True)
        _write_formal_em_mdp(workdir / "formal_em.mdp")
        _write_formal_annealing_mdp(workdir / "formal_annealing.mdp")
        _center_gro_z(source_gro, workdir / "input_centered.gro")
        forcefield_dir = _single_forcefield_dir(package_dir)
        topology_bundle_staging = _stage_formal_annealing_topology_bundle(
            source_top,
            workdir,
            forcefield_dir,
        )
        wall_atomtype_overlay = _ensure_wall_atomtype_overlay(
            workdir / "topol.top", forcefield_dir
        )
        pre_em = _run_gmx_grompp_mdrun(
            workdir,
            gmx_executable=gmx_executable,
            mdp="formal_em.mdp",
            coordinates="input_centered.gro",
            topology="topol.top",
            deffnm="formal_pre_em",
            ntomp=ntomp,
            request_gpu=request_gpu,
        )
        annealing = {"success": False, "skipped": True, "reason": "pre_em_failed"}
        post_em = {"success": False, "skipped": True, "reason": "annealing_failed"}
        if pre_em.get("success"):
            annealing = _run_formal_annealing_segmented(
                workdir,
                gmx_executable=gmx_executable,
                mdp="formal_annealing.mdp",
                coordinates="formal_pre_em.gro",
                topology="topol.top",
                deffnm="formal_annealing",
                ntomp=ntomp,
                request_gpu=request_gpu,
            )
        if annealing.get("success"):
            post_em = _run_gmx_grompp_mdrun(
                workdir,
                gmx_executable=gmx_executable,
                mdp="formal_em.mdp",
                coordinates="formal_annealing.gro",
                topology="topol.top",
                deffnm="formal_post_em",
                ntomp=ntomp,
                request_gpu=request_gpu,
            )
    if xlink_summary.is_file() and not (workdir / "xlink_balance_summary.csv").is_file():
        shutil.copy2(xlink_summary, workdir / "xlink_balance_summary.csv")

    wrapped_post_em_name = "formal_post_em_xy_wrapped.gro"
    xy_wrap_audit = (
        _wrap_gro_xy_for_qc(
            workdir / "formal_post_em.gro", workdir / wrapped_post_em_name
        )
        if post_em.get("success")
        else {}
    )
    production_membrane_qc = (
        run_membrane_visual_geometry_qc(
            workdir,
            gro=wrapped_post_em_name,
            top="topol.top",
            prefix=f"system{system}_post_annealing_wrapped_production_geometry_qc",
        )
        if post_em.get("success")
        else {}
    )
    if xy_wrap_audit:
        write_json(workdir / "formal_post_em_xy_wrap_audit.json", xy_wrap_audit)
    visualization_audit = (
        write_xy_unwrapped_gro_for_visualization(
            workdir,
            gro="formal_post_em.gro",
            top="topol.top",
            output="formal_post_em_xy_unwrapped_visualization.gro",
        )
        if post_em.get("success")
        else {}
    )

    geometry_qc = (
        _qc(workdir, "formal_post_em.gro", f"system{system}_post_annealing_qc", jobs)
        if post_em.get("success")
        else {}
    )
    membrane_qc = (
        run_membrane_visual_geometry_qc(
            workdir,
            gro="formal_post_em.gro",
            top="topol.top",
            prefix=f"system{system}_post_annealing_membrane_visual_geometry_qc",
        )
        if post_em.get("success")
        else {}
    )
    dry_qc_rc = -1
    dry_qc_stdout = workdir / "dry_membrane_qc.stdout"
    scores_path = workdir / "post_annealing_candidate_scores.tsv"
    uniformity_audit_path = workdir / "post_annealing_uniformity_qc_audit.json"
    if post_em.get("success"):
        if scores_path.is_file():
            scores_path.unlink()
        env = os.environ.copy()
        env["Num_of_Chain"] = str(chains)
        command = [
            sys.executable,
            "-m",
            "crosspargen.dry_membrane_uniformity_qc",
            "--gro",
            "formal_post_em.gro",
            "--label",
            f"system{system}_formal_candidate_0",
            "--out",
            str(scores_path.name),
            "--crosslinker-resname",
            "XLK",
            "--num-chains",
            str(chains),
            "--audit",
            uniformity_audit_path.name,
            "--overwrite",
        ]
        if (workdir / "xlink_balance_summary.csv").is_file():
            command.extend(["--xlink-summary", "xlink_balance_summary.csv"])
        dry_qc_rc = _run_logged(command, workdir, dry_qc_stdout, env=env)
    uniformity_qc = (
        read_json(uniformity_audit_path) if uniformity_audit_path.is_file() else {}
    )

    final_bond = geometry_qc.get("bond", {})
    final_detect = geometry_qc.get("detect", {})
    final_angle = geometry_qc.get("angle", {})
    final_planarity = geometry_qc.get("planarity", {})
    accepted = (
        bool(post_em.get("success"))
        and post_em.get("maximum_force") is not None
        and float(post_em["maximum_force"]) < 500.0
        and int(final_bond.get("missing_param_count", -1)) == 0
        and int(final_bond.get("fail_count", -1)) == 0
        and int(final_detect.get("piercing_count", -1)) == 0
        and int(final_angle.get("missing_params", -1)) == 0
        and int(final_angle.get("fail_count", -1)) == 0
        and bool(membrane_qc.get("accepted_membrane_geometry"))
        and bool(production_membrane_qc.get("accepted_membrane_geometry"))
        and int(production_membrane_qc.get("out_of_box_atom_count", -1)) == 0
        and dry_qc_rc == 0
        and scores_path.is_file()
        and bool(uniformity_qc.get("accepted"))
    )
    current_mdrun_invocations = sum(
        1
        for record in annealing.get("mdrun_segment_records", [])
        if isinstance(record, dict)
        and isinstance(record.get("command"), list)
        and "mdrun" in record["command"]
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_formal_post_crosslink_annealing",
        "executed": True,
        "accepted": accepted,
        "required": True,
        **schedule,
        "workdir": str(workdir),
        "input_structure": str(source_gro),
        "input_topology": str(source_top),
        "input_sha256": {
            "structure": _sha256(source_gro),
            "topology": _sha256(source_top),
            "topology_semantic": topology_semantic_sha256(source_top),
        },
        "centered_input": str(workdir / "input_centered.gro"),
        "topology_bundle_staging": topology_bundle_staging,
        "wall_atomtype_overlay": wall_atomtype_overlay,
        "pre_em": pre_em,
        "annealing": annealing,
        "post_em": post_em,
        "formal_dynamics_reused": reuse_completed_dynamics,
        "formal_dynamics_resume_assessment": dynamics_resume,
        "formal_dynamics_mdrun_invocations_current_run": (
            0 if reuse_completed_dynamics else current_mdrun_invocations
        ),
        "post_em_xy_wrap": xy_wrap_audit,
        "xy_unwrapped_visualization": visualization_audit,
        "dry_qc_returncode": dry_qc_rc,
        "dry_qc_scores": str(scores_path),
        "uniformity_qc": uniformity_qc,
        "uniformity_qc_audit": str(uniformity_audit_path),
        "membrane_visual_geometry_qc": membrane_qc,
        "wrapped_production_geometry_qc": production_membrane_qc,
        "gpu_requested": request_gpu,
    }
    dynamics_substage = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_formal_annealing_dynamics",
        "accepted": bool(
            annealing.get("success")
            and annealing.get("target_reached")
            and (workdir / "formal_annealing.gro").is_file()
            and (workdir / "formal_annealing.cpt").is_file()
        ),
        "status": "migrated_valid" if reuse_completed_dynamics else "completed_current_run",
        "reused_existing_completed_stage": reuse_completed_dynamics,
        "mdrun_invocations_current_run": audit[
            "formal_dynamics_mdrun_invocations_current_run"
        ],
        "target_time_ps": annealing.get("target_time_ps"),
        "last_checkpoint_time_ps": annealing.get("last_checkpoint_time_ps"),
        "trajectory_gro": str(workdir / "formal_annealing.gro"),
        "trajectory_gro_sha256": (
            _sha256(workdir / "formal_annealing.gro")
            if (workdir / "formal_annealing.gro").is_file()
            else None
        ),
        "checkpoint": str(workdir / "formal_annealing.cpt"),
        "checkpoint_sha256": (
            _sha256(workdir / "formal_annealing.cpt")
            if (workdir / "formal_annealing.cpt").is_file()
            else None
        ),
        "resume_assessment": dynamics_resume,
    }
    post_em_substage = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_formal_post_em",
        "accepted": bool(
            post_em.get("success")
            and post_em.get("maximum_force") is not None
            and float(post_em["maximum_force"]) < 500.0
            and (workdir / "formal_post_em.gro").is_file()
        ),
        "status": "migrated_valid" if reuse_completed_dynamics else "completed_current_run",
        "reused_existing_completed_stage": reuse_completed_dynamics,
        "maximum_force": post_em.get("maximum_force"),
        "maximum_force_limit": 500.0,
        "structure": str(workdir / "formal_post_em.gro"),
        "structure_sha256": (
            _sha256(workdir / "formal_post_em.gro")
            if (workdir / "formal_post_em.gro").is_file()
            else None
        ),
    }
    write_json(package_dir / "formal_annealing_dynamics_audit.json", dynamics_substage)
    write_json(package_dir / "formal_post_em_audit.json", post_em_substage)
    write_json(package_dir / "formal_annealing_audit.json", audit)
    post_qc = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_post_annealing_qc",
        "executed": bool(post_em.get("success")),
        "accepted": accepted,
        "required": True,
        "geometry_qc": geometry_qc,
        "membrane_visual_geometry_qc": membrane_qc,
        "wrapped_production_geometry_qc": production_membrane_qc,
        "dry_qc_returncode": dry_qc_rc,
        "dry_qc_scores": str(scores_path),
        "uniformity_qc": uniformity_qc,
        "uniformity_qc_audit": str(uniformity_audit_path),
        "final_structure": str(workdir / wrapped_post_em_name),
        "unwrapped_post_em_structure": str(workdir / "formal_post_em.gro"),
        "xy_unwrapped_visualization": visualization_audit,
        "final_topology": str(workdir / "topol.top"),
        "post_em_xy_wrap": xy_wrap_audit,
        "acceptance": {
            "missing_params": final_bond.get("missing_param_count"),
            "bond_fail_count": final_bond.get("fail_count"),
            "piercing_count": final_detect.get("piercing_count"),
            "angle_missing_params": final_angle.get("missing_params"),
            "angle_fail_count": final_angle.get("fail_count"),
            "planarity_failure_count": final_planarity.get("failure_count"),
            "membrane_z_crossing_bond_count": membrane_qc.get("z_crossing_bond_count"),
            "membrane_out_of_box_atom_count": membrane_qc.get("out_of_box_atom_count"),
            "membrane_periodic_out_of_primary_cell_atom_count": membrane_qc.get(
                "periodic_out_of_primary_cell_atom_count"
            ),
            "membrane_nonperiodic_out_of_box_atom_count": membrane_qc.get(
                "nonperiodic_out_of_box_atom_count"
            ),
            "membrane_ring_planarity_fail_count": membrane_qc.get("ring_planarity_fail_count"),
            "membrane_visual_cross_box_bond_count": membrane_qc.get("visual_cross_box_bond_count"),
            "wrapped_production_out_of_box_atom_count": production_membrane_qc.get(
                "out_of_box_atom_count"
            ),
            "wrapped_production_z_crossing_bond_count": production_membrane_qc.get(
                "z_crossing_bond_count"
            ),
            "wrapped_production_ring_planarity_fail_count": production_membrane_qc.get(
                "ring_planarity_fail_count"
            ),
            "Fmax": post_em.get("maximum_force"),
            "Fmax_limit": 500.0,
        },
    }
    write_json(package_dir / "post_annealing_dry_qc.json", post_qc)
    return audit, post_qc


def _parse_gromacs_energy_xvg(path: Path) -> dict[str, Any]:
    legends: dict[int, str] = {}
    rows: list[list[float]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        match = re.match(r'@\s+s(\d+)\s+legend\s+"([^"]+)"', line)
        if match:
            legends[int(match.group(1))] = match.group(2)
            continue
        if not line or line.startswith(("#", "@")):
            continue
        rows.append([float(value) for value in line.split()])
    if not rows or not legends:
        raise ValueError(f"No energy records found in {path}")
    width = len(rows[0])
    if any(len(row) != width for row in rows):
        raise ValueError(f"Inconsistent energy row width in {path}")
    expected_width = len(legends) + 1
    if width != expected_width:
        raise ValueError(
            f"Energy columns {width} do not match {len(legends)} legends in {path}"
        )
    array = np.asarray(rows, dtype=float)
    records: dict[str, Any] = {}
    units = {
        "Potential": "kJ/mol",
        "Total Energy": "kJ/mol",
        "Temperature": "K",
        "Pressure": "bar",
        "Volume": "nm^3",
        "Density": "kg/m^3",
        "Enthalpy": "kJ/mol",
    }
    for index, name in sorted(legends.items()):
        values = array[:, index + 1]
        records[name] = {
            "unit": units.get(name),
            "first": float(values[0]),
            "last": float(values[-1]),
            "mean": float(np.mean(values)),
            "standard_deviation": float(np.std(values)),
            "minimum": float(np.min(values)),
            "maximum": float(np.max(values)),
        }
    return {
        "frame_count": int(array.shape[0]),
        "time_start_ps": float(array[0, 0]),
        "time_end_ps": float(array[-1, 0]),
        "records": records,
    }


def _run_gromacs_energy_export(
    workdir: Path,
    *,
    gmx_executable: str,
    energy_file: Path,
    terms: list[str],
    stem: str,
) -> dict[str, Any]:
    xvg_path = workdir / f"{stem}.xvg"
    stdout_path = workdir / f"{stem}.stdout"
    command = [gmx_executable, "energy", "-f", energy_file.name, "-o", xvg_path.name]
    completed = subprocess.run(
        command,
        cwd=workdir,
        input="\n".join([*terms, "0", ""]),
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    stdout_path.write_text(completed.stdout, encoding="utf-8")
    audit: dict[str, Any] = {
        "command": command,
        "returncode": completed.returncode,
        "source_energy_file": str(energy_file),
        "xvg": str(xvg_path),
        "stdout": str(stdout_path),
        "requested_terms": terms,
    }
    if completed.returncode != 0 or not xvg_path.is_file():
        audit.update({"success": False, "error": "gmx energy export failed"})
        return audit
    try:
        parsed = _parse_gromacs_energy_xvg(xvg_path)
    except (OSError, ValueError) as error:
        audit.update({"success": False, "error": str(error)})
        return audit
    def normalized_term(name: str) -> str:
        return re.sub(r"[^a-z0-9]", "", name.lower())

    available_terms = {
        normalized_term(name) for name in parsed["records"]
    }
    missing = sorted(
        term for term in terms if normalized_term(term) not in available_terms
    )
    audit.update(parsed)
    audit["missing_terms"] = missing
    audit["success"] = not missing
    return audit


def _extract_bulk3d_final_thermodynamics(
    workdir: Path,
    *,
    gmx_executable: str,
) -> dict[str, Any]:
    """Record final-segment NPT state and quenched post-EM energy."""
    workdir = workdir.resolve()
    part_files = sorted(workdir.glob("formal_annealing.part*.edr"))
    post_em_file = workdir / "formal_post_em.edr"
    audit_path = workdir / "bulk3d_final_thermodynamics.json"
    if not part_files or not post_em_file.is_file():
        audit = {
            "created_at": utc_timestamp(),
            "phase": "periodic_3d_bulk_final_thermodynamics",
            "success": False,
            "error": "Final annealing segment or post-EM energy file is missing.",
            "annealing_part_count": len(part_files),
            "post_em_energy_exists": post_em_file.is_file(),
        }
        write_json(audit_path, audit)
        return audit
    annealing = _run_gromacs_energy_export(
        workdir,
        gmx_executable=gmx_executable,
        energy_file=part_files[-1],
        terms=[
            "Potential",
            "Total-Energy",
            "Temperature",
            "Pressure",
            "Volume",
            "Density",
            "Enthalpy",
        ],
        stem="bulk3d_final_annealing_thermodynamics",
    )
    post_em = _run_gromacs_energy_export(
        workdir,
        gmx_executable=gmx_executable,
        energy_file=post_em_file,
        terms=["Potential", "Pressure"],
        stem="bulk3d_final_post_em_energy",
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "periodic_3d_bulk_final_thermodynamics",
        "success": bool(annealing.get("success") and post_em.get("success")),
        "final_annealing_segment": annealing,
        "final_post_em": post_em,
    }
    write_json(audit_path, audit)
    return audit


def audit_existing_bulk3d_run(
    package_dir: Path,
    *,
    gmx_executable: str = "gmx",
    recover_completion: bool = True,
) -> dict[str, Any]:
    """Verify and backfill an already completed periodic bulk run.

    This deliberately does not enter any construction or dynamics stage.  It is
    intended for adding derived thermodynamic evidence to historical accepted
    runs without invalidating or repeating their expensive upstream work.
    """

    package_dir = package_dir.resolve()
    workdir = package_dir / "formal_bulk3d_annealing"
    production_dir = package_dir / "make_bulk_crosslinked"
    audit_path = package_dir / "bulk3d_existing_run_verification_audit.json"
    target_path = package_dir / "target_system.json"
    selector_path = _bulk3d_selector_audit_path(package_dir)
    stage_paths = {
        "target_system": target_path,
        "bonded_coverage": package_dir / "cu_state_bonded_coverage.json",
        "selector": selector_path,
        "raw_crosslinked_build": package_dir / "full_raw_build_audit.json",
        "topology": package_dir / "copolymer_topology_audit.json",
        "counterion_neutrality": package_dir / "neutral_final_validation_audit.json",
        "cleanup": package_dir / "cleanup_loop_audit.json",
        "final_geometry_qc": package_dir / "final_qc.json",
        "formal_annealing": package_dir / "formal_bulk3d_annealing_audit.json",
        "post_annealing_qc": package_dir / "post_annealing_bulk3d_qc.json",
        "final_candidate_selection": package_dir
        / "bulk3d_final_candidate_selection.json",
        "production_stage": production_dir / "bulk3d_stage_complete.json",
    }
    stages: dict[str, dict[str, Any]] = {}
    loaded: dict[str, dict[str, Any]] = {}
    for name, path in stage_paths.items():
        item: dict[str, Any] = {
            "path": str(path),
            "exists": path.is_file(),
        }
        if path.is_file():
            item["sha256_before_backfill"] = _sha256(path)
            try:
                payload = read_json(path)
            except (OSError, ValueError, json.JSONDecodeError) as error:
                item["read_error"] = f"{type(error).__name__}: {error}"
            else:
                loaded[name] = payload
                item["accepted"] = payload.get("accepted")
                item["success"] = payload.get("success")
                item["phase"] = payload.get("phase")
        stages[name] = item

    target = loaded.get("target_system", {})
    coverage = loaded.get("bonded_coverage", {})
    selector = loaded.get("selector", {})
    raw = loaded.get("raw_crosslinked_build", {})
    topology = loaded.get("topology", {})
    neutral = loaded.get("counterion_neutrality", {})
    cleanup = loaded.get("cleanup", {})
    final_qc = loaded.get("final_geometry_qc", {})
    formal = loaded.get("formal_annealing", {})
    post_qc = loaded.get("post_annealing_qc", {})
    selection = loaded.get("final_candidate_selection", {})
    production = loaded.get("production_stage", {})
    annealing = formal.get("annealing", {})
    post_em = formal.get("post_em", {})
    uniformity = post_qc.get("bulk3d_uniformity_qc", {})
    acceptance = post_qc.get("acceptance", {})
    source_isolation = coverage.get("source_isolation_gate", {})
    specbond = topology.get("specbond_check", {})
    missing_parameters = topology.get("missing_bonded_parameter_audit", {})
    neutral_counterions = neutral.get("counterions", {})
    final_structure = Path(str(post_qc.get("final_structure", "")))
    final_topology = Path(str(post_qc.get("final_topology", "")))
    production_forcefields = sorted(production_dir.glob("*.ff"))

    checks = {
        "target_is_20_chains": int(target.get("chains", -1)) == 20,
        "target_dp_is_150": int(target.get("cus_per_chain", -1)) == 150,
        "target_crosslinks_is_240": int(target.get("crosslinks", -1)) == 240,
        "target_counterions_is_480": int(target.get("expected_counterions", -1))
        == 480,
        "target_is_fully_periodic_xyz": target.get("geometry_mode")
        == "periodic_3d_bulk"
        and formal.get("pbc_dimensions") == "xyz",
        "forcefield_source_isolation_accepted": bool(coverage.get("accepted"))
        and bool(source_isolation.get("accepted"))
        and int(coverage.get("unresolved_unique_requirement_count", -1)) == 0,
        "selector_accepted": bool(selector.get("accepted")),
        "selector_has_240_crosslinks": int(
            selector.get("selected_link_count", -1)
        )
        == 240,
        "raw_build_complete": bool(raw.get("success"))
        and int(raw.get("chains", -1)) == 20
        and int(raw.get("cus_per_chain", -1)) == 150
        and int(raw.get("crosslinks", -1)) == 240,
        "topology_complete": bool(topology.get("success"))
        and int(topology.get("expected_counterions_cl", -1)) == 480,
        "reacted_specbonds_complete": bool(specbond.get("passed"))
        and int(specbond.get("checked", -1)) == 480
        and int(specbond.get("matched", -1)) == 480
        and int(specbond.get("missing", -1)) == 0,
        "bonded_parameters_complete": bool(missing_parameters.get("accepted"))
        and int(missing_parameters.get("missing_occurrence_count", -1)) == 0
        and int(missing_parameters.get("unresolved_message_count", -1)) == 0,
        "counterion_neutrality_accepted": bool(neutral.get("accepted")),
        "counterion_inventory_and_charge_exact": int(
            neutral_counterions.get("counterion_count", -1)
        )
        == 480
        and int(neutral_counterions.get("gro_counterion_count", -1)) == 480
        and int(neutral_counterions.get("topology_counterion_count", -1)) == 480
        and abs(float(neutral_counterions.get("effective_total_charge_e", 1.0)))
        < 1.0e-8,
        "cleanup_accepted": bool(cleanup.get("accepted")),
        "final_geometry_qc_accepted": bool(final_qc.get("accepted")),
        "final_network_is_single_component": bool(
            final_qc.get("network_connectivity_accepted")
        )
        and int(final_qc.get("network_component_count", -1)) == 1,
        "final_pbc_geometry_consistent": int(
            final_qc.get("membrane_nonperiodic_out_of_box_atom_count", -1)
        )
        == 0
        and int(final_qc.get("membrane_out_of_box_atom_count", -1)) == 0
        and int(
            final_qc.get("membrane_periodic_out_of_primary_cell_atom_count", -1)
        )
        == 0,
        "formal_annealing_accepted": bool(formal.get("accepted")),
        "formal_annealing_reached_11ns": bool(annealing.get("success"))
        and bool(annealing.get("target_reached"))
        and float(annealing.get("last_checkpoint_time_ps") or 0.0) >= 11000.0,
        "formal_post_em_complete": bool(post_em.get("success"))
        and (workdir / "formal_post_em.gro").is_file()
        and (workdir / "formal_post_em.edr").is_file(),
        "post_annealing_qc_accepted": bool(post_qc.get("accepted")),
        "bond_qc_clean": int(acceptance.get("bond_fail_count", -1)) == 0
        and int(acceptance.get("missing_params", -1)) == 0,
        "angle_qc_clean": int(acceptance.get("angle_fail_count", -1)) == 0
        and int(acceptance.get("angle_missing_params", -1)) == 0,
        "piercing_qc_clean": int(acceptance.get("piercing_count", -1)) == 0,
        "force_qc_clean": acceptance.get("Fmax") is not None
        and float(acceptance["Fmax"])
        < float(acceptance.get("Fmax_limit", 500.0)),
        "uniformity_accepted": bool(uniformity.get("accepted"))
        and int(uniformity.get("crosslink_count", -1)) == 240,
        "final_selection_accepted": bool(selection.get("accepted")),
        "production_stage_accepted": bool(production.get("accepted")),
        "final_structure_and_topology_exist": final_structure.is_file()
        and final_topology.is_file(),
        "published_structure_exists": (
            production_dir / "selected_periodic_3d_crosslinked_bulk.gro"
        ).is_file(),
        "published_topology_exists": (production_dir / "topol.top").is_file(),
        "published_forcefield_exists": len(production_forcefields) == 1
        and production_forcefields[0].is_dir(),
    }
    foundational_accepted = all(checks.values())
    thermodynamics = (
        _extract_bulk3d_final_thermodynamics(
            workdir,
            gmx_executable=gmx_executable,
        )
        if foundational_accepted
        else {
            "success": False,
            "reason_not_executed": (
                "Existing stage evidence did not pass every prerequisite check."
            ),
        }
    )
    checks["thermodynamics_recorded"] = bool(thermodynamics.get("success"))

    published: list[str] = []
    if thermodynamics.get("success"):
        formal["thermodynamics"] = thermodynamics
        formal["thermodynamics_backfilled_at"] = utc_timestamp()
        formal["accepted"] = True
        post_qc["thermodynamics"] = thermodynamics
        post_qc.setdefault("acceptance", {})["thermodynamics_recorded"] = True
        post_qc["accepted"] = True
        write_json(stage_paths["formal_annealing"], formal)
        write_json(stage_paths["post_annealing_qc"], post_qc)
        for source, name in (
            (
                workdir / "bulk3d_final_thermodynamics.json",
                "bulk3d_final_thermodynamics.json",
            ),
            (
                workdir / "bulk3d_final_annealing_thermodynamics.xvg",
                "bulk3d_final_annealing_thermodynamics.xvg",
            ),
            (
                workdir / "bulk3d_final_post_em_energy.xvg",
                "bulk3d_final_post_em_energy.xvg",
            ),
        ):
            if source.is_file():
                production_dir.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, production_dir / name)
                published.append(str(production_dir / name))

    accepted = all(checks.values())
    audit = {
        "created_at": utc_timestamp(),
        "phase": "periodic_3d_bulk_existing_run_verification",
        "accepted": accepted,
        "package_dir": str(package_dir),
        "read_only_dynamics": True,
        "dynamics_reexecuted": False,
        "checks": checks,
        "failed_checks": sorted(name for name, passed in checks.items() if not passed),
        "stage_evidence": stages,
        "thermodynamics": thermodynamics,
        "published_thermodynamics": published,
    }
    write_json(audit_path, audit)

    completion_path = package_dir / "bulk3d_completion_audit.json"
    if recover_completion and accepted:
        previous_completion = (
            read_json(completion_path) if completion_path.is_file() else {}
        )
        backup_path = package_dir / "bulk3d_completion_audit.before_existing_run_recovery.json"
        if completion_path.is_file() and not previous_completion.get("accepted"):
            if not backup_path.exists():
                shutil.copy2(completion_path, backup_path)
            target_payload = target
            completion = {
                "created_at": utc_timestamp(),
                "phase": "periodic_3d_bulk_integrated_system_completion",
                "geometry_mode": "periodic_3d_bulk",
                "pbc_dimensions": "xyz",
                "system": target.get("system_label"),
                "accepted": True,
                "package_dir": str(package_dir),
                "target_system": target_payload,
                "chains": target.get("chains"),
                "cus_per_chain": target.get("cus_per_chain"),
                "crosslinks": target.get("crosslinks"),
                "counterions_required": target.get("expected_counterions"),
                "recovered_from_existing_stage_audits": True,
                "recovery_reason": (
                    "A later full-pipeline retry overwrote the completion audit, "
                    "while immutable downstream formal annealing, final QC, and "
                    "published production evidence remained accepted."
                ),
                "overwritten_completion_backup": str(backup_path),
                "existing_run_verification": audit,
                "formal_annealing": formal,
                "post_annealing_dry_qc": post_qc,
                "candidate_final_selection": selection,
                "dry_stage_complete": production,
                "remaining_required_gates": [],
            }
        else:
            completion = previous_completion
            completion["system"] = completion.get("system") or target.get(
                "system_label"
            )
            completion["accepted"] = True
            completion["formal_annealing"] = formal
            completion["post_annealing_dry_qc"] = post_qc
            completion["effective_final_post_annealing_qc"] = post_qc
            completion["candidate_final_selection"] = selection
            completion["dry_stage_complete"] = production
            completion["existing_run_verification"] = audit
            completion["remaining_required_gates"] = []
        write_json(completion_path, completion)
        published_files = list(production.get("published_files", []))
        for path in [*map(Path, published), completion_path, audit_path]:
            destination = production_dir / path.name
            if path.resolve() != destination.resolve():
                shutil.copy2(path, destination)
            destination_text = str(destination)
            if destination_text not in published_files:
                published_files.append(destination_text)
        production["published_files"] = published_files
        production["existing_run_verification"] = str(
            production_dir / audit_path.name
        )
        production["completion_audit"] = str(
            production_dir / completion_path.name
        )
        write_json(stage_paths["production_stage"], production)
        completion["dry_stage_complete"] = production
        write_json(completion_path, completion)
        shutil.copy2(completion_path, production_dir / completion_path.name)
        audit["completion_audit_recovered"] = bool(
            not previous_completion.get("accepted")
        )
        audit["completion_audit"] = str(completion_path)
        write_json(audit_path, audit)
        shutil.copy2(audit_path, production_dir / audit_path.name)
    return audit


def run_formal_post_crosslink_bulk3d_annealing(
    package_dir: Path,
    *,
    system: str,
    gmx_executable: str = "gmx",
    ntomp: int = 8,
    request_gpu: bool = True,
    execute: bool = False,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Anneal a crosslinked bulk under xyz PBC and apply bulk-only QC."""
    from .bulk3d_qc import run_bulk3d_uniformity_qc
    from .cleanup_engine import stage_topology_workspace
    from .pe_aromatic_cleanup import _qc

    package_dir = package_dir.resolve()
    final_qc_path = package_dir / "final_qc.json"
    selector_path = _bulk3d_selector_audit_path(package_dir)
    workdir = package_dir / "formal_bulk3d_annealing"
    workdir.mkdir(parents=True, exist_ok=True)
    em_source = MAINLINE_ROOT / "configs" / "formal_bulk3d_em.mdp"
    anneal_source = MAINLINE_ROOT / "configs" / "formal_bulk3d_annealing_11ns.mdp"
    shutil.copy2(em_source, workdir / "formal_em.mdp")
    shutil.copy2(anneal_source, workdir / "formal_annealing.mdp")
    schedule = {
        "gromacs_ntmpi": 1,
        "gromacs_ntomp": ntomp,
        "dt_ps": 0.001,
        "nsteps": 11000000,
        "total_time_ns": 11.0,
        "annealing_time_ps": [0, 2000, 3000, 5000, 6000, 8000, 9000, 11000],
        "annealing_temp_K": [300, 1500, 1500, 300, 300, 1500, 1500, 300],
        "pressure_coupling": "C-rescale isotropic",
        "pressure_bar": 100.0,
    }
    blocker = None
    if not final_qc_path.is_file():
        blocker = "final_qc.json is missing"
    elif not read_json(final_qc_path).get("accepted"):
        blocker = "final_qc.json is not accepted"
    elif not selector_path.is_file():
        blocker = "bulk3d selector audit is missing"
    if blocker or not execute:
        audit = {
            "created_at": utc_timestamp(),
            "phase": "periodic_3d_bulk_formal_post_crosslink_annealing",
            "executed": False,
            "accepted": False,
            "required": True,
            "blocked": bool(blocker),
            "blocker": blocker,
            "reason_not_executed": (
                blocker or "Formal bulk3d annealing execution flag was not enabled."
            ),
            "pbc_dimensions": "xyz",
            **schedule,
        }
        post_qc = {
            "created_at": utc_timestamp(),
            "phase": "periodic_3d_bulk_post_annealing_qc",
            "executed": False,
            "accepted": False,
            "reason_not_executed": audit["reason_not_executed"],
        }
        write_json(package_dir / "formal_bulk3d_annealing_audit.json", audit)
        write_json(package_dir / "post_annealing_bulk3d_qc.json", post_qc)
        return audit, post_qc

    existing_audit_path = package_dir / "formal_bulk3d_annealing_audit.json"
    existing_post_qc_path = package_dir / "post_annealing_bulk3d_qc.json"
    if existing_audit_path.is_file() and existing_post_qc_path.is_file():
        existing_audit = read_json(existing_audit_path)
        existing_post_qc = read_json(existing_post_qc_path)
        existing_annealing = existing_audit.get("annealing", {})
        existing_post_em = existing_audit.get("post_em", {})
        if (
            existing_audit.get("accepted")
            and existing_post_qc.get("accepted")
            and existing_annealing.get("success")
            and existing_annealing.get("target_reached")
            and float(existing_annealing.get("last_checkpoint_time_ps") or 0.0)
            >= 11000.0
            and existing_post_em.get("success")
            and (workdir / "formal_post_em.gro").is_file()
            and (workdir / "formal_post_em.edr").is_file()
        ):
            thermodynamics = _extract_bulk3d_final_thermodynamics(
                workdir,
                gmx_executable=gmx_executable,
            )
            existing_audit["thermodynamics"] = thermodynamics
            existing_audit["accepted"] = bool(thermodynamics.get("success"))
            existing_audit["thermodynamics_backfilled_at"] = utc_timestamp()
            existing_post_qc["thermodynamics"] = thermodynamics
            existing_post_qc.setdefault("acceptance", {})[
                "thermodynamics_recorded"
            ] = bool(thermodynamics.get("success"))
            existing_post_qc["accepted"] = bool(
                existing_post_qc.get("accepted") and thermodynamics.get("success")
            )
            write_json(existing_audit_path, existing_audit)
            write_json(existing_post_qc_path, existing_post_qc)
            return existing_audit, existing_post_qc

    final_qc = read_json(final_qc_path)
    source_gro = Path(str(final_qc["final_structure"])).resolve()
    source_top = Path(str(final_qc["final_topology"])).resolve()
    stage_topology_workspace(
        source_gro,
        source_top,
        workdir,
        resolver_roots=[package_dir / "generated_forcefield"],
    )
    try:
        _ensure_workdir_forcefield_alias(workdir, _single_forcefield_dir(package_dir))
    except FileExistsError:
        pass
    pre_em = _run_gmx_grompp_mdrun(
        workdir,
        gmx_executable=gmx_executable,
        mdp="formal_em.mdp",
        coordinates="conf.gro",
        topology="topol.top",
        deffnm="formal_pre_em",
        ntomp=ntomp,
        request_gpu=request_gpu,
    )
    annealing: dict[str, Any] = {"success": False, "skipped": True}
    post_em: dict[str, Any] = {"success": False, "skipped": True}
    if pre_em.get("success"):
        annealing = _run_formal_annealing_segmented(
            workdir,
            gmx_executable=gmx_executable,
            mdp="formal_annealing.mdp",
            coordinates="formal_pre_em.gro",
            topology="topol.top",
            deffnm="formal_annealing",
            ntomp=ntomp,
            request_gpu=request_gpu,
        )
    if annealing.get("success"):
        post_em = _run_gmx_grompp_mdrun(
            workdir,
            gmx_executable=gmx_executable,
            mdp="formal_em.mdp",
            coordinates="formal_annealing.gro",
            topology="topol.top",
            deffnm="formal_post_em",
            ntomp=ntomp,
            request_gpu=request_gpu,
        )
    thermodynamics = (
        _extract_bulk3d_final_thermodynamics(
            workdir,
            gmx_executable=gmx_executable,
        )
        if annealing.get("success") and post_em.get("success")
        else {
            "success": False,
            "reason_not_executed": "Accepted annealing and post-EM are required.",
        }
    )
    geometry_qc = (
        _qc(workdir, "formal_post_em.gro", f"system{system}_bulk3d_post_qc", 32)
        if post_em.get("success")
        else {}
    )
    uniformity_qc = (
        run_bulk3d_uniformity_qc(
            workdir / "formal_post_em.gro",
            selector_audit_path=selector_path,
            output_path=workdir / "bulk3d_uniformity_qc.json",
        )
        if post_em.get("success")
        else {}
    )
    bond = geometry_qc.get("bond", {})
    detect = geometry_qc.get("detect", {})
    angle = geometry_qc.get("angle", {})
    accepted = bool(
        post_em.get("success")
        and post_em.get("maximum_force") is not None
        and float(post_em["maximum_force"]) < 500.0
        and int(bond.get("missing_param_count", -1)) == 0
        and int(bond.get("fail_count", -1)) == 0
        and int(detect.get("piercing_count", -1)) == 0
        and int(angle.get("missing_params", -1)) == 0
        and int(angle.get("fail_count", -1)) == 0
        and uniformity_qc.get("accepted")
        and thermodynamics.get("success")
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "periodic_3d_bulk_formal_post_crosslink_annealing",
        "executed": True,
        "accepted": accepted,
        "required": True,
        "pbc_dimensions": "xyz",
        **schedule,
        "workdir": str(workdir),
        "input_structure": str(source_gro),
        "input_topology": str(source_top),
        "pre_em": pre_em,
        "annealing": annealing,
        "post_em": post_em,
        "thermodynamics": thermodynamics,
        "geometry_qc": geometry_qc,
        "bulk3d_uniformity_qc": uniformity_qc,
    }
    post_qc = {
        "created_at": utc_timestamp(),
        "phase": "periodic_3d_bulk_post_annealing_qc",
        "executed": bool(post_em.get("success")),
        "accepted": accepted,
        "geometry_qc": geometry_qc,
        "bulk3d_uniformity_qc": uniformity_qc,
        "final_structure": str(workdir / "formal_post_em.gro"),
        "final_topology": str(workdir / "topol.top"),
        "acceptance": {
            "missing_params": bond.get("missing_param_count"),
            "bond_fail_count": bond.get("fail_count"),
            "piercing_count": detect.get("piercing_count"),
            "angle_missing_params": angle.get("missing_params"),
            "angle_fail_count": angle.get("fail_count"),
            "Fmax": post_em.get("maximum_force"),
            "Fmax_limit": 500.0,
            "spatial_and_topological_uniformity": uniformity_qc.get("accepted"),
            "thermodynamics_recorded": thermodynamics.get("success"),
        },
    }
    write_json(package_dir / "formal_bulk3d_annealing_audit.json", audit)
    write_json(package_dir / "post_annealing_bulk3d_qc.json", post_qc)
    return audit, post_qc


def run_integrated_annealing_energy_search(
    package_dir: Path,
    *,
    system: str,
    chains: int,
    gmx_executable: str,
    request_gpu: bool,
    options: dict[str, Any] | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Continue formal annealing until the quenched-energy search saturates."""
    from .annealing_energy_search import run_annealing_energy_search
    from .membrane_geometry_qc import (
        run_membrane_visual_geometry_qc,
        write_xy_unwrapped_gro_for_visualization,
    )
    from .pe_aromatic_cleanup import _qc

    package_dir = package_dir.resolve()
    formal_dir = package_dir / "formal_annealing"
    run_dir = package_dir / "annealing_energy_search"
    integration_audit_path = package_dir / "annealing_energy_search_integration_audit.json"
    post_qc_path = package_dir / "annealing_energy_search_post_qc.json"
    formal_audit_path = package_dir / "formal_annealing_audit.json"
    formal_audit = (
        read_json(formal_audit_path) if formal_audit_path.is_file() else {}
    )
    if not formal_audit.get("accepted"):
        blocker = "Accepted formal annealing is required before adaptive energy search."
        audit = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_integrated_annealing_energy_search",
            "executed": False,
            "accepted": False,
            "required": True,
            "blocked": True,
            "blocker": blocker,
            "formal_annealing_audit": str(formal_audit_path),
        }
        post_qc = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_annealing_energy_search_post_qc",
            "executed": False,
            "accepted": False,
            "required": True,
            "blocker": blocker,
        }
        write_json(integration_audit_path, audit)
        write_json(post_qc_path, post_qc)
        return audit, post_qc

    settings = {
        "completed_cycles": 2,
        "min_cycles": 3,
        "max_cycles": 10,
        "patience": 2,
        "energy_tolerance_per_atom": 0.001,
        "pressure_bar": 100.0,
        "high_temperature_k": 1500.0,
        "ntomp": 8,
        "maxh_per_segment": 0.03,
    }
    settings.update(options or {})
    search = run_annealing_energy_search(
        formal_dir,
        run_dir,
        completed_cycles=int(settings["completed_cycles"]),
        min_cycles=int(settings["min_cycles"]),
        max_cycles=int(settings["max_cycles"]),
        patience=int(settings["patience"]),
        energy_tolerance_per_atom=float(
            settings["energy_tolerance_per_atom"]
        ),
        pressure_bar=float(settings["pressure_bar"]),
        high_temperature_k=float(settings["high_temperature_k"]),
        gmx_executable=gmx_executable,
        ntomp=int(settings["ntomp"]),
        request_gpu=request_gpu,
        maxh_per_segment=float(settings["maxh_per_segment"]),
        execute=True,
    )
    if not search.get("accepted"):
        audit = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_integrated_annealing_energy_search",
            "executed": True,
            "accepted": False,
            "required": True,
            "blocked": True,
            "blocker": search.get("blocker") or search.get("status"),
            "settings": settings,
            "energy_search": search,
        }
        post_qc = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_annealing_energy_search_post_qc",
            "executed": False,
            "accepted": False,
            "required": True,
            "blocker": "Annealing energy search did not saturate successfully.",
        }
        write_json(integration_audit_path, audit)
        write_json(post_qc_path, post_qc)
        return audit, post_qc

    source_gro = Path(str(search["best_observed_minimum"])).resolve()
    source_top = (formal_dir / "topol.top").resolve()
    if not source_gro.is_file() or not source_top.is_file():
        raise FileNotFoundError(
            f"Adaptive annealing selected output is incomplete: {source_gro} {source_top}"
        )

    qc_dir = run_dir / "best_observed_final_qc"
    qc_dir.mkdir(parents=True, exist_ok=True)
    best_gro = qc_dir / "best_observed_minimum.gro"
    topol = qc_dir / "topol.top"
    shutil.copy2(source_gro, best_gro)
    final_topology_bundle = _materialize_package_topology_bundle(
        source_top,
        topol,
        _single_forcefield_dir(package_dir),
        audit_path=qc_dir / "topology_bundle_staging_audit.json",
        stage="adaptive_annealing_final_topology_bundle_publication",
    )
    xlink_summary = package_dir / "xlink_balance_summary.csv"
    if not xlink_summary.is_file():
        raise FileNotFoundError(
            "Crosslinked dry2d uniformity QC requires the selector topology "
            f"summary: {xlink_summary}"
        )
    shutil.copy2(xlink_summary, qc_dir / xlink_summary.name)

    wrapped_name = "best_observed_minimum_xy_wrapped.gro"
    xy_wrap_audit = _wrap_gro_xy_for_qc(best_gro, qc_dir / wrapped_name)
    write_json(qc_dir / "best_observed_minimum_xy_wrap_audit.json", xy_wrap_audit)
    geometry_qc = _qc(
        qc_dir,
        best_gro.name,
        f"system{system}_best_observed_energy_minimum_qc",
        32,
    )
    membrane_qc = run_membrane_visual_geometry_qc(
        qc_dir,
        gro=best_gro.name,
        top=topol.name,
        prefix=f"system{system}_best_observed_membrane_geometry_qc",
    )
    production_membrane_qc = run_membrane_visual_geometry_qc(
        qc_dir,
        gro=wrapped_name,
        top=topol.name,
        prefix=f"system{system}_best_observed_wrapped_production_geometry_qc",
    )
    visualization_audit = write_xy_unwrapped_gro_for_visualization(
        qc_dir,
        gro=best_gro.name,
        top=topol.name,
        output="best_observed_minimum_xy_unwrapped_visualization.gro",
    )

    scores_path = qc_dir / "best_observed_candidate_scores.tsv"
    dry_qc_stdout = qc_dir / "dry_membrane_qc.stdout"
    uniformity_audit_path = qc_dir / "best_observed_uniformity_qc_audit.json"
    dry_qc_rc = -1
    if scores_path.is_file():
        scores_path.unlink()
    env = os.environ.copy()
    env["Num_of_Chain"] = str(chains)
    command = [
        sys.executable,
        "-m",
        "crosspargen.dry_membrane_uniformity_qc",
        "--gro",
        best_gro.name,
        "--label",
        f"system{system}_best_observed_energy_minimum",
        "--out",
        scores_path.name,
        "--crosslinker-resname",
        "XLK",
        "--num-chains",
        str(chains),
        "--audit",
        uniformity_audit_path.name,
        "--overwrite",
    ]
    command.extend(["--xlink-summary", "xlink_balance_summary.csv"])
    dry_qc_rc = _run_logged(command, qc_dir, dry_qc_stdout, env=env)
    uniformity_qc = (
        read_json(uniformity_audit_path) if uniformity_audit_path.is_file() else {}
    )

    valid_cycles = [
        row
        for row in search.get("cycles", [])
        if row.get("valid_candidate")
        and row.get("potential_energy_kj_mol") is not None
    ]
    best_cycle = (
        min(valid_cycles, key=lambda row: float(row["potential_energy_kj_mol"]))
        if valid_cycles
        else {}
    )
    final_bond = geometry_qc.get("bond", {})
    final_detect = geometry_qc.get("detect", {})
    final_angle = geometry_qc.get("angle", {})
    final_planarity = geometry_qc.get("planarity", {})
    maximum_force = best_cycle.get("maximum_force_kj_mol_nm")
    accepted = (
        maximum_force is not None
        and float(maximum_force) < 500.0
        and int(final_bond.get("missing_param_count", -1)) == 0
        and int(final_bond.get("fail_count", -1)) == 0
        and int(final_detect.get("piercing_count", -1)) == 0
        and int(final_angle.get("missing_params", -1)) == 0
        and int(final_angle.get("fail_count", -1)) == 0
        and bool(membrane_qc.get("accepted_membrane_geometry"))
        and bool(production_membrane_qc.get("accepted_membrane_geometry"))
        and int(production_membrane_qc.get("out_of_box_atom_count", -1)) == 0
        and dry_qc_rc == 0
        and scores_path.is_file()
        and bool(uniformity_qc.get("accepted"))
    )
    post_qc = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_annealing_energy_search_post_qc",
        "executed": True,
        "accepted": accepted,
        "required": True,
        "energy_search_audit": str(
            run_dir / "annealing_energy_saturation_audit.json"
        ),
        "best_cycle": best_cycle.get("cycle"),
        "best_energy_kj_mol": search.get("best_energy_kj_mol"),
        "geometry_qc": geometry_qc,
        "membrane_visual_geometry_qc": membrane_qc,
        "wrapped_production_geometry_qc": production_membrane_qc,
        "dry_qc_returncode": dry_qc_rc,
        "dry_qc_scores": str(scores_path),
        "uniformity_qc": uniformity_qc,
        "uniformity_qc_audit": str(uniformity_audit_path),
        "final_structure": str(qc_dir / wrapped_name),
        "unwrapped_post_em_structure": str(best_gro),
        "xy_unwrapped_visualization": visualization_audit,
        "final_topology": str(topol),
        "final_topology_bundle": final_topology_bundle,
        "post_em_xy_wrap": xy_wrap_audit,
        "acceptance": {
            "missing_params": final_bond.get("missing_param_count"),
            "bond_fail_count": final_bond.get("fail_count"),
            "piercing_count": final_detect.get("piercing_count"),
            "angle_missing_params": final_angle.get("missing_params"),
            "angle_fail_count": final_angle.get("fail_count"),
            "planarity_failure_count": final_planarity.get("failure_count"),
            "membrane_z_crossing_bond_count": membrane_qc.get(
                "z_crossing_bond_count"
            ),
            "membrane_out_of_box_atom_count": membrane_qc.get(
                "out_of_box_atom_count"
            ),
            "wrapped_production_out_of_box_atom_count": production_membrane_qc.get(
                "out_of_box_atom_count"
            ),
            "Fmax": maximum_force,
            "Fmax_limit": 500.0,
        },
    }
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_integrated_annealing_energy_search",
        "executed": True,
        "accepted": bool(search.get("accepted") and accepted),
        "required": True,
        "settings": settings,
        "energy_search": search,
        "post_qc": post_qc,
    }
    write_json(post_qc_path, post_qc)
    write_json(integration_audit_path, audit)
    return audit, post_qc


def _float_or_inf(value: Any) -> float:
    try:
        return float(value)
    except Exception:
        return float("inf")


def _primary_failure_from_stages(
    *,
    topology: dict[str, Any],
    counterions: dict[str, Any],
    cleanup: dict[str, Any],
    formal_annealing: dict[str, Any],
    post_annealing_qc: dict[str, Any],
) -> dict[str, Any]:
    """Return the earliest actionable failure instead of the final cascade."""

    if not topology.get("success"):
        return {
            "primary_failure_phase": "post_crosslink_topology",
            "primary_failure_code": "post_crosslink_topology_failed",
            "primary_failure_message": str(topology.get("blocker") or "Topology gate failed."),
        }
    if not counterions.get("passed"):
        return {
            "primary_failure_phase": "counterion_insertion",
            "primary_failure_code": "counterion_gate_failed",
            "primary_failure_message": str(counterions.get("blocker") or "Counterion gate failed."),
        }
    if not cleanup.get("accepted"):
        engine = cleanup.get("cleanup", {}) if isinstance(cleanup.get("cleanup"), dict) else {}
        final_em = engine.get("final_em", {}) if isinstance(engine.get("final_em"), dict) else {}
        grompp_command = final_em.get("grompp_command", [])
        failed_mdp = None
        if isinstance(grompp_command, list) and "-f" in grompp_command:
            mdp_index = grompp_command.index("-f") + 1
            if mdp_index < len(grompp_command):
                failed_mdp = grompp_command[mdp_index]
        grompp_log_value = final_em.get("grompp_log")
        grompp_log = Path(str(grompp_log_value)) if grompp_log_value else None
        missing_atomtypes: list[str] = []
        if grompp_log is not None and grompp_log.is_file():
            text = grompp_log.read_text(encoding="utf-8", errors="ignore")
            missing_atomtypes.extend(
                re.findall(r"Specified wall atom type\s+(\S+)\s+is not defined", text)
            )
            missing_atomtypes.extend(re.findall(r"Atomtype\s+(\S+)\s+not found", text))
        missing_atomtypes = sorted(set(missing_atomtypes))
        return {
            "primary_failure_phase": "post_crosslink_cleanup_final_gromacs_em",
            "primary_failure_code": (
                "missing_gromacs_wall_atomtype"
                if missing_atomtypes
                else "post_crosslink_cleanup_failed"
            ),
            "primary_failure_message": (
                "Post-crosslink final GROMACS EM is missing atomtype(s): "
                + ", ".join(missing_atomtypes)
                if missing_atomtypes
                else "Post-crosslink cleanup or its final GROMACS EM did not pass."
            ),
            "grompp_returncode": final_em.get("grompp_returncode"),
            "failed_mdp": failed_mdp,
            "failed_topology": cleanup.get("final_topology"),
            "grompp_log": str(grompp_log) if grompp_log is not None else None,
            "missing_atomtypes": missing_atomtypes,
        }
    if not formal_annealing.get("accepted"):
        return {
            "primary_failure_phase": "formal_annealing",
            "primary_failure_code": "formal_annealing_not_accepted",
            "primary_failure_message": str(
                formal_annealing.get("blocker")
                or formal_annealing.get("reason_not_executed")
                or "Formal annealing did not pass."
            ),
        }
    if not post_annealing_qc.get("accepted"):
        return {
            "primary_failure_phase": "post_annealing_qc",
            "primary_failure_code": "post_annealing_qc_failed",
            "primary_failure_message": "Post-annealing hard QC did not pass.",
        }
    return {
        "primary_failure_phase": None,
        "primary_failure_code": None,
        "primary_failure_message": None,
    }


def run_final_candidate_selection(
    package_dir: Path,
    *,
    system: str,
    crosslinks: int,
    chains: int,
    min_successful_candidates: int = 3,
    scores_path_override: Path | None = None,
    post_qc_override: dict[str, Any] | None = None,
    selection_source: str = "formal_annealing",
    uniformity_report_only: bool = False,
    release_gmx: str | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    package_dir = package_dir.resolve()
    formal_dir = package_dir / "formal_annealing"
    scores_path = (
        scores_path_override.resolve()
        if scores_path_override is not None
        else formal_dir / "post_annealing_candidate_scores.tsv"
    )
    post_qc = (
        post_qc_override
        if post_qc_override is not None
        else (
            read_json(package_dir / "post_annealing_dry_qc.json")
            if (package_dir / "post_annealing_dry_qc.json").is_file()
            else {}
        )
    )
    rows: list[dict[str, Any]] = []
    if scores_path.is_file() and scores_path.stat().st_size > 0:
        with scores_path.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))

    gate_rows: list[dict[str, Any]] = []
    accepted_rows: list[dict[str, Any]] = []
    gate_contract = effective_strict_uniformity_limits(
        expected_crosslinks=crosslinks,
        num_chains=chains,
    )
    for row in rows:
        checks = strict_uniformity_checks(
            row,
            expected_crosslinks=crosslinks,
            num_chains=chains,
        )
        strict_uniformity_accepted = all(checks.values())
        accepted = bool(post_qc.get("accepted")) and bool(
            checks["exact_crosslink_count"]
            and (uniformity_report_only or strict_uniformity_accepted)
        )
        if accepted:
            accepted_rows.append(row)
        gate_rows.append(
            {
                "system": system,
                "candidate": row.get("label", ""),
                "accepted": accepted,
                "acceptance_policy": (
                    "geometry_and_exact_crosslink_count_with_uniformity_report_only"
                    if uniformity_report_only
                    else "strict_uniformity_hard_gates"
                ),
                "strict_uniformity_accepted": strict_uniformity_accepted,
                "effective_chain_pair_coverage_min": gate_contract[
                    "effective_limits"
                ]["chain_pair_coverage_min"],
                "effective_min_partner_degree_min": gate_contract[
                    "effective_limits"
                ]["min_partner_degree_min"],
                **{key: row.get(key, "") for key in sorted(row)},
                **{f"gate_{key}": value for key, value in checks.items()},
            }
        )
    if not gate_rows:
        gate_rows.append(
            {
                "system": system,
                "candidate": "",
                "accepted": False,
                "reason": "no_post_annealing_candidate_scores",
            }
        )
    write_csv_rows(package_dir / "candidate_hard_gate_scores.csv", gate_rows)

    enough_candidates = len(accepted_rows) >= min_successful_candidates
    selected = None
    if enough_candidates:
        selected = min(accepted_rows, key=lambda row: (_float_or_inf(row.get("score")), row.get("label", "")))
    selection = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_final_candidate_selection",
        "executed": bool(rows),
        "accepted": bool(selected),
        "required": True,
        "system": system,
        "selection_source": selection_source,
        "uniformity_report_only": uniformity_report_only,
        "uniformity_gate_policy_version": UNIFORMITY_GATE_POLICY_VERSION,
        "crosslinks_expected": crosslinks,
        "chains": chains,
        "min_successful_candidates": min_successful_candidates,
        "hard_gate_pass_count": len(accepted_rows),
        "hard_gates": {
            "exact_crosslink_count": crosslinks,
            **gate_contract["effective_limits"],
            "requested_limits": gate_contract["requested_limits"],
            "topology_diversity_targets": gate_contract[
                "topology_diversity_targets"
            ],
            "enforcement": (
                "report_only_except_exact_crosslink_count_and_post_qc"
                if uniformity_report_only
                else "strict"
            ),
        },
        "selected_candidate": selected.get("label") if selected else None,
        "selected_metrics": selected or {},
        "reason_not_accepted": None
        if selected
        else (
            f"Only {len(accepted_rows)} candidates passed hard gates; "
            f"need at least {min_successful_candidates}."
        ),
        "candidate_scores": str(scores_path),
        "hard_gate_scores": str(package_dir / "candidate_hard_gate_scores.csv"),
        "pareto_style_ranking": (
            "Single-score compromise is used until multiple formal candidates "
            "are generated in this integrated mainline path."
        ),
    }
    write_json(package_dir / "candidate_pareto_selection.json", selection)

    target_dir = package_dir / "make_membrane_crosslinked"
    topology_bundle_publication: dict[str, Any] = {}
    release_validation: dict[str, Any] = {}
    if selected:
        target_dir.mkdir(parents=True, exist_ok=True)
        source_structure = Path(str(post_qc.get("final_structure", formal_dir / "formal_post_em.gro")))
        for source, name in (
            (source_structure, "selected_dry_crosslinked_membrane.gro"),
            (scores_path, "candidate_scores.tsv"),
            (package_dir / "candidate_hard_gate_scores.csv", "candidate_hard_gate_scores.csv"),
            (package_dir / "candidate_pareto_selection.json", "candidate_pareto_selection.json"),
        ):
            if source.is_file():
                shutil.copy2(source, target_dir / name)
        source_topology = Path(
            str(post_qc.get("final_topology", formal_dir / "topol.top"))
        ).resolve()
        if not inspect_topology_bundle(source_topology)["accepted"]:
            source_topology = (formal_dir / "topol.top").resolve()
        topology_bundle_publication = _materialize_package_topology_bundle(
            source_topology,
            target_dir / "topol.top",
            _single_forcefield_dir(package_dir),
            audit_path=target_dir / "topology_bundle_publication_audit.json",
            stage="dry2d_selected_output_topology_bundle_publication",
        )
        if release_gmx is not None:
            release_validation = record_membrane_release(
                target_dir / "selected_dry_crosslinked_membrane.gro",
                formal_dir / "formal_em.mdp",
                gmx=release_gmx,
                source_structure=source_structure,
            )
    published = bool(selected) and (not release_validation or release_validation["accepted"])
    dry_stage_complete = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_selected_output_package",
        "accepted": published,
        "required": True,
        "target_dir": str(target_dir),
        "selected_candidate": selected.get("label") if selected else None,
        "reason_not_created": (
            release_validation.get("failure_reason") if selected else selection["reason_not_accepted"]
        ),
        "topology_bundle_publication": topology_bundle_publication,
        "release_validation": release_validation,
    }
    if selected:
        write_json(target_dir / "dry_stage_complete.json", dry_stage_complete)
    write_json(package_dir / "dry_stage_complete.json", dry_stage_complete)
    return selection, dry_stage_complete


def _copy_plan_outputs_to_goal_names(package_dir: Path) -> dict[str, Any]:
    mapping = [
        ("crosslink_selection_report.csv", "candidate_selection_report.csv"),
        ("crosslink_selection_report.csv", "xlink_selection_report.csv"),
        ("crosslink_balance_summary.csv", "xlink_balance_summary.csv"),
        ("crosslink_balance_summary.csv", "candidate_balance_summary.csv"),
        ("crosslink_balance_summary.json", "candidate_balance_summary.json"),
        ("membrane_endpoint_plan.csv", "candidate_endpoint_mapping.csv"),
    ]
    copied: dict[str, str] = {}
    for src_name, dst_name in mapping:
        src = package_dir / src_name
        dst = package_dir / dst_name
        if src.exists():
            shutil.copy2(src, dst)
            copied[dst_name] = str(dst)
    links = read_csv_rows(package_dir / "candidate_selection_report.csv")
    xy_bins = 5
    z_bins = 6
    spatial_rows: list[dict[str, Any]] = []
    for row in links:
        xy_gap = float(row.get("xy_gap_A_plan", 0.0))
        z_gap = float(row.get("z_gap_A_plan", 0.0))
        spatial_rows.append(
            {
                "link_id": row["link_id"],
                "chain_a": row["chain_a"],
                "chain_b": row["chain_b"],
                "xy_gap_A_plan": xy_gap,
                "z_gap_A_plan": z_gap,
                "xy_bin_proxy": min(xy_bins - 1, int(xy_gap // 20.0)),
                "z_gap_bin_proxy": min(z_bins - 1, int(z_gap // 2.0)),
            }
        )
    write_csv_rows(package_dir / "candidate_spatial_bins.csv", spatial_rows)
    copied["candidate_spatial_bins.csv"] = str(package_dir / "candidate_spatial_bins.csv")
    return copied


def _pdb2gmx_input_from_topology_audit(topology: dict[str, Any]) -> str | None:
    command = topology.get("commands", {}).get("pdb2gmx")
    if not isinstance(command, list):
        return None
    for idx, item in enumerate(command[:-1]):
        if item == "-f":
            return str(command[idx + 1])
    return None


def _candidate_file_evidence(package_dir: Path) -> dict[str, Any]:
    required = {
        "candidate_selection_report": package_dir / "candidate_selection_report.csv",
        "candidate_endpoint_mapping": package_dir / "candidate_endpoint_mapping.csv",
        "candidate_balance_summary": package_dir / "candidate_balance_summary.json",
        "candidate_spatial_bins": package_dir / "candidate_spatial_bins.csv",
    }
    files = {name: str(path) for name, path in required.items() if path.is_file()}
    selection_rows = read_csv_rows(required["candidate_selection_report"]) if required["candidate_selection_report"].is_file() else []
    endpoint_rows = read_csv_rows(required["candidate_endpoint_mapping"]) if required["candidate_endpoint_mapping"].is_file() else []
    balance = (
        read_json(required["candidate_balance_summary"])
        if required["candidate_balance_summary"].is_file()
        else {}
    )
    return {
        "files": files,
        "candidate_selection_rows": len(selection_rows),
        "endpoint_mapping_rows": len(endpoint_rows),
        "balance": balance,
        "has_minimum_candidate_files": len(files) == len(required),
    }


def _reuse_selector_raw_from_existing_evidence(
    package_dir: Path,
    *,
    system: str,
    selector: dict[str, Any],
    raw: dict[str, Any],
    topology: dict[str, Any],
    final_qc: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    topology_success = bool(topology.get("success"))
    final_qc_clean = bool(final_qc.get("accepted"))
    candidate_evidence = _candidate_file_evidence(package_dir)
    raw_pdb = _pdb2gmx_input_from_topology_audit(topology)
    raw_pdb_exists = bool(raw_pdb and Path(raw_pdb).is_file())
    can_infer = bool(
        candidate_evidence["has_minimum_candidate_files"]
        and (topology_success or final_qc_clean)
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_resume_selector_raw_reuse",
        "system": system,
        "can_infer_selector_and_raw_build": can_infer,
        "topology_success": topology_success,
        "final_qc_clean": final_qc_clean,
        "raw_pdb_from_topology": raw_pdb,
        "raw_pdb_exists": raw_pdb_exists,
        "candidate_evidence": candidate_evidence,
        "original_selector_accepted": bool(selector.get("accepted_as_selector_plan")),
        "original_raw_success": bool(raw.get("success")),
    }
    if can_infer and not selector.get("accepted_as_selector_plan"):
        selector = {
            **selector,
            "accepted_as_selector_plan": True,
            "reused_existing_candidate_files": True,
            "inferred_from_existing_topology_or_final_qc": True,
            "candidate_evidence": candidate_evidence,
            "original_selector_accepted_before_resume_inference": audit[
                "original_selector_accepted"
            ],
            "resume_inference_note": (
                "Candidate files plus successful topology/final QC prove this "
                "candidate set had already been used to build the dry crosslinked "
                "membrane. This prevents a later plan-only selector refresh from "
                "invalidating existing production evidence."
            ),
        }
    if can_infer and not raw.get("success"):
        raw = {
            **raw,
            "success": True,
            "full_all_atom_membrane_built": True,
            "blocked": False,
            "reused_existing_raw_build": True,
            "inferred_from_existing_topology_or_final_qc": True,
            "raw_pdb": raw_pdb,
            "raw_pdb_exists": raw_pdb_exists,
            "topology_audit": str(package_dir / "copolymer_topology_audit.json"),
            "final_qc_audit": str(package_dir / "final_qc.json"),
            "original_raw_success_before_resume_inference": audit["original_raw_success"],
        }
    audit["selector_accepted_after_inference"] = bool(
        selector.get("accepted_as_selector_plan")
    )
    audit["raw_success_after_inference"] = bool(raw.get("success"))
    write_json(package_dir / "dry2d_resume_reuse_audit.json", audit)
    return selector, raw


def _recorded_selector_distance_window(completion: dict[str, Any]) -> tuple[float, ...]:
    if "selector_distance_window_A" in completion:
        return tuple(completion["selector_distance_window_A"])
    config = (
        completion.get("candidate_selection", {})
        .get("plan_provenance", {})
        .get("selector_config", {})
    )
    return (
        DEFAULT_SELECTOR_DISTANCE_WINDOW_A[0],
        config.get("selector_window_max_distance_A", DEFAULT_SELECTOR_DISTANCE_WINDOW_A[1]),
    )


def _reuse_completed_candidate(
    completion_path: Path,
    *,
    system: str,
    candidate_index: int,
    chains: int,
    cus_per_chain: int,
    crosslinks: int,
    box_height_nm: float,
    box_nm: tuple[float, float, float] | None,
    uniformity_report_only: bool,
    selector_distance_policy: str = "window",
    selector_distance_window_A: tuple[float, float] = DEFAULT_SELECTOR_DISTANCE_WINDOW_A,
) -> dict[str, Any] | None:
    """Reuse a terminal candidate, reclassifying only its acceptance policy."""
    if not completion_path.is_file():
        return None

    existing = read_json(completion_path)
    target = existing.get("target_system", {})
    stored_box = tuple(float(value) for value in target.get("box_lengths_nm", []))
    requested_box = tuple(float(value) for value in (box_nm or ()))
    same_box = stored_box == requested_box
    same_request = bool(
        existing.get("system") == system
        and int(existing.get("candidate_index", -1)) == candidate_index
        and int(existing.get("chains", -1)) == chains
        and int(existing.get("cus_per_chain", -1)) == cus_per_chain
        and int(existing.get("crosslinks", -1)) == crosslinks
        and abs(float(target.get("box_height_nm", -1.0)) - box_height_nm)
        < 1.0e-12
        and same_box
        and existing.get("initial_packing_policy_version")
        == INITIAL_PACKING_POLICY_VERSION
        and existing.get("lammps_wall_model_version")
        == DRY2D_LAMMPS_WALL_MODEL_VERSION
        and existing.get("selector_distance_policy", "window")
        == selector_distance_policy
        and _recorded_selector_distance_window(existing) == tuple(selector_distance_window_A)
    )
    terminal = bool(existing.get("candidate_final_selection", {}).get("executed"))
    if not same_request or not terminal:
        return None

    effective_qc = existing.get("effective_final_post_annealing_qc") or (
        existing.get("post_annealing_dry_qc", {})
    )
    uniformity_qc = effective_qc.get("uniformity_qc", {})
    if (
        uniformity_qc.get("implementation_version")
        != UNIFORMITY_QC_IMPLEMENTATION_VERSION
    ):
        return None

    existing_report_only = bool(
        existing.get("candidate_final_selection", {}).get(
            "uniformity_report_only", False
        )
    )
    existing_gate_policy = existing.get("candidate_final_selection", {}).get(
        "uniformity_gate_policy_version"
    )
    candidate_package = completion_path.parent
    selected_topology = candidate_package / "make_membrane_crosslinked" / "topol.top"
    selected_bundle = (
        inspect_topology_bundle(selected_topology)
        if selected_topology.is_file()
        else {"accepted": False, "includes": []}
    )
    selected_bundle_portable = bool(
        selected_bundle.get("accepted")
        and not any(
            row.get("kind") == "external_absolute"
            for row in selected_bundle.get("includes", [])
        )
    )
    strict_gate_policy_stale = bool(
        not uniformity_report_only
        and existing_gate_policy != UNIFORMITY_GATE_POLICY_VERSION
    )
    if (
        existing_report_only != uniformity_report_only
        or strict_gate_policy_stale
        or not selected_bundle_portable
    ):
        previous_selection = existing.get("candidate_final_selection", {})
        scores_value = previous_selection.get("candidate_scores")
        scores_path = Path(str(scores_value)) if scores_value else None
        refreshed_selection, refreshed_output = run_final_candidate_selection(
            candidate_package,
            system=system,
            crosslinks=crosslinks,
            chains=chains,
            min_successful_candidates=1,
            scores_path_override=scores_path,
            post_qc_override=effective_qc,
            selection_source=str(
                previous_selection.get("selection_source", "resume_reclassification")
            ),
            uniformity_report_only=uniformity_report_only,
        )
        nonselection_remaining = [
            gate
            for gate in existing.get("remaining_required_gates", [])
            if gate
            not in {
                "run_final_candidate_hard_gates_and_pareto_selection",
                "copy_selected_output_to_make_membrane_crosslinked",
            }
        ]
        existing["candidate_final_selection"] = refreshed_selection
        existing["dry_stage_complete"] = refreshed_output
        existing["remaining_required_gates"] = nonselection_remaining
        if not refreshed_selection.get("accepted"):
            existing["remaining_required_gates"].append(
                "run_final_candidate_hard_gates_and_pareto_selection"
            )
        if not refreshed_output.get("accepted"):
            existing["remaining_required_gates"].append(
                "copy_selected_output_to_make_membrane_crosslinked"
            )
        existing["accepted"] = bool(
            not existing["remaining_required_gates"]
            and refreshed_selection.get("accepted")
            and refreshed_output.get("accepted")
        )
        existing["acceptance_policy_reclassified_at"] = utc_timestamp()
        write_json(completion_path, existing)

    print(
        f"CrossParGen: reusing completed candidate {candidate_index} from "
        f"{completion_path}"
    )
    return existing


def _selector_plan_resume_fingerprint(selector: dict[str, Any]) -> str:
    provenance = selector.get("plan_provenance") or {}
    payload = {
        "version": provenance.get("version"),
        "selector_config": provenance.get("selector_config"),
        "source_gro": provenance.get("source_gro"),
        "source_gro_sha256": provenance.get("source_gro_sha256"),
        "selector_implementation_sha256": provenance.get(
            "selector_implementation_sha256"
        ),
        "selector_reference_sha256": provenance.get("selector_reference_sha256"),
        "output_sha256": provenance.get("output_sha256"),
    }
    encoded = json.dumps(
        payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")
    return hashlib.sha256(encoded).hexdigest()


def _reuse_all_atom_raw_build(
    package_dir: Path,
    *,
    selector: dict[str, Any],
    chains: int,
    cus_per_chain: int,
    crosslinks: int,
    candidate_index: int,
    geometry_mode: str,
    target_system_fingerprint: str,
) -> dict[str, Any] | None:
    audit_path = package_dir / "full_raw_build_audit.json"
    if not audit_path.is_file():
        return None
    existing = read_json(audit_path)
    raw_pdb_value = existing.get("raw_pdb")
    inventory_value = existing.get("residue_inventory")
    insertion_value = existing.get("crosslink_insertion_map")
    raw_dir = package_dir / "crosslinked_full_2d_raw"
    paths = {
        "raw_pdb": (
            resolve_package_audit_path(
                package_dir,
                raw_pdb_value,
                fallback=raw_dir / Path(str(raw_pdb_value)).name,
            )
            if raw_pdb_value
            else None
        ),
        "residue_inventory": (
            resolve_package_audit_path(
                package_dir,
                inventory_value,
                fallback=raw_dir / Path(str(inventory_value)).name,
            )
            if inventory_value
            else None
        ),
        "crosslink_insertion_map": (
            resolve_package_audit_path(
                package_dir,
                insertion_value,
                fallback=raw_dir / Path(str(insertion_value)).name,
            )
            if insertion_value
            else None
        ),
    }
    paths_exist = all(path is not None and path.is_file() for path in paths.values())
    selector_fingerprint = _selector_plan_resume_fingerprint(selector)
    provenance = existing.get("resume_provenance", {})
    recorded_hashes = provenance.get("output_sha256", {})
    current_hashes = {
        name: _sha256(path) if path is not None and path.is_file() else None
        for name, path in paths.items()
    }
    hashes_match = bool(
        not recorded_hashes
        or all(recorded_hashes.get(name) == value for name, value in current_hashes.items())
    )
    selector_compatible = bool(
        provenance.get("selector_plan_fingerprint") == selector_fingerprint
        or (
            selector.get("legacy_selector_plan_fingerprint")
            and provenance.get("selector_plan_fingerprint")
            == selector.get("legacy_selector_plan_fingerprint")
            and selector.get("selector_reused")
            and selector.get("provenance_validation", {}).get("accepted")
        )
        or (
            not provenance
            and selector.get("selector_reused")
            and existing.get("provenance_validation", {}).get("accepted")
        )
    )
    compatible = bool(
        existing.get("success")
        and existing.get("full_all_atom_membrane_built")
        and int(existing.get("chains", -1)) == chains
        and int(existing.get("cus_per_chain", -1)) == cus_per_chain
        and int(existing.get("crosslinks", -1)) == crosslinks
        and int(existing.get("candidate_index", -1)) == candidate_index
        and existing.get("geometry_mode") == geometry_mode
        and existing.get("crosslinker_z_bounds_passed", True)
        and existing.get("target_system_fingerprint")
        in (None, target_system_fingerprint)
        and paths_exist
        and hashes_match
        and selector_compatible
    )
    if not compatible:
        return None
    runtime = {
        **existing,
        **{name: str(path) for name, path in paths.items() if path is not None},
        "target_system_fingerprint": target_system_fingerprint,
        "resume_semantics_version": RESUME_SEMANTICS_VERSION,
        "resume_status": "valid" if provenance else "migrated_valid",
        "reused_existing_completed_stage": True,
        "reused_existing_audit": str(audit_path),
        "resume_provenance": {
            "selector_plan_fingerprint": selector_fingerprint,
            "output_sha256": current_hashes,
        },
        "selector_provenance_migration": selector.get("provenance_migration"),
    }
    recorded = {
        **runtime,
        **{
            name: package_audit_path(package_dir, path)
            for name, path in paths.items()
            if path is not None
        },
    }
    write_json(audit_path, recorded)
    target_audit = paths["raw_pdb"].parent / "full_raw_build_audit.json"
    if target_audit.parent.is_dir():
        write_json(target_audit, recorded)
    return runtime


def _record_raw_build_resume_provenance(
    package_dir: Path,
    raw: dict[str, Any],
    selector: dict[str, Any],
    *,
    target_system_fingerprint: str,
) -> dict[str, Any]:
    paths = {
        "raw_pdb": Path(str(raw["raw_pdb"])).resolve(),
        "residue_inventory": Path(str(raw["residue_inventory"])).resolve(),
        "crosslink_insertion_map": Path(str(raw["crosslink_insertion_map"])).resolve(),
    }
    runtime = {
        **raw,
        **{name: str(path) for name, path in paths.items()},
        "target_system_fingerprint": target_system_fingerprint,
        "resume_semantics_version": RESUME_SEMANTICS_VERSION,
        "resume_provenance": {
            "selector_plan_fingerprint": _selector_plan_resume_fingerprint(selector),
            "output_sha256": {
                name: _sha256(path) if path.is_file() else None
                for name, path in paths.items()
            },
        },
    }
    recorded = {
        **runtime,
        **{
            name: package_audit_path(package_dir, path)
            for name, path in paths.items()
        },
    }
    write_json(package_dir / "full_raw_build_audit.json", recorded)
    target_audit = paths["raw_pdb"].parent / "full_raw_build_audit.json"
    if target_audit.parent.is_dir():
        write_json(target_audit, recorded)
    return runtime


def _reuse_topology_gate(
    package_dir: Path,
    *,
    raw: dict[str, Any],
    system: str,
    expected_counterions: int,
    pbc_dimensions: str,
    target_system_fingerprint: str,
) -> dict[str, Any] | None:
    audit_path = package_dir / "copolymer_topology_audit.json"
    if not audit_path.is_file() or not raw.get("reused_existing_completed_stage"):
        return None
    existing = read_json(audit_path)
    raw_pdb = resolve_package_audit_path(
        package_dir,
        raw.get("raw_pdb"),
        fallback=(
            package_dir
            / "crosslinked_full_2d_raw"
            / Path(str(raw.get("raw_pdb", "raw.pdb"))).name
        ),
    )
    topology_value = existing.get("topology")
    coordinates_value = existing.get("coordinates")
    probe_dir = raw_pdb.parent / "pdb2gmx_probe_current_resp"
    topology = (
        resolve_package_audit_path(
            package_dir,
            topology_value,
            fallback=probe_dir / Path(str(topology_value)).name,
        )
        if topology_value
        else None
    )
    coordinates = (
        resolve_package_audit_path(
            package_dir,
            coordinates_value,
            fallback=probe_dir / Path(str(coordinates_value)).name,
        )
        if coordinates_value
        else None
    )
    provenance = existing.get("resume_provenance", {})
    published_topology = raw_pdb.parent / "topol.top"
    published_coordinates = raw_pdb.parent / "conf.gro"
    trusted_topology_sha256 = provenance.get("topology_sha256")
    resolver_roots = []
    generated_forcefield_root = package_dir / "generated_forcefield"
    if generated_forcefield_root.is_dir():
        resolver_roots.append(generated_forcefield_root)
    bundle_migration = {
        "accepted": False,
        "applied": False,
        "reason": "probe_topology_or_published_topology_missing",
    }
    if topology is not None and topology.is_file() and published_topology.is_file():
        bundle_assessment = assess_topology_bundle_migration(
            published_topology,
            topology,
            trusted_provenance_sha256=trusted_topology_sha256,
            resolver_roots=resolver_roots,
        )
        if bundle_assessment["already_complete"]:
            bundle_migration = {
                "accepted": True,
                "applied": False,
                "assessment": bundle_assessment,
                "final_bundle": bundle_assessment["published_bundle"],
            }
        elif bundle_assessment["repairable"]:
            bundle_migration = migrate_topology_bundle_from_provenance(
                published_topology,
                topology,
                trusted_provenance_sha256=trusted_topology_sha256,
                resolver_roots=resolver_roots,
                audit_path=package_dir
                / "topology_bundle_resume_migration_audit.json",
            )
    published_bundle = (
        inspect_topology_bundle(
            published_topology, resolver_roots=resolver_roots
        )
        if published_topology.is_file()
        else {"accepted": False, "bundle_sha256": None, "files": []}
    )
    current = {
        "raw_pdb_sha256": _sha256(raw_pdb) if raw_pdb.is_file() else None,
        "topology_sha256": _sha256(topology) if topology and topology.is_file() else None,
        "topology_semantic_sha256": (
            topology_semantic_sha256(topology)
            if topology and topology.is_file()
            else None
        ),
        "coordinates_sha256": (
            _sha256(coordinates)
            if coordinates and coordinates.is_file()
            else None
        ),
        "published_topology_sha256": (
            _sha256(published_topology) if published_topology.is_file() else None
        ),
        "published_topology_bundle_sha256": published_bundle.get("bundle_sha256"),
        "published_topology_bundle_files": published_bundle.get("files", []),
    }
    provenance_compatible = bool(
        not provenance
        or (
            provenance.get("raw_pdb_sha256") == current["raw_pdb_sha256"]
            and provenance.get("coordinates_sha256") == current["coordinates_sha256"]
            and (
                provenance.get("topology_sha256") == current["topology_sha256"]
                or provenance.get("topology_semantic_sha256")
                == current["topology_semantic_sha256"]
            )
        )
    )
    compatible = bool(
        existing.get("success")
        and existing.get("system") == system
        and int(
            existing.get(
                "expected_counterions",
                existing.get("expected_counterions_cl", -1),
            )
        ) == expected_counterions
        and existing.get("pbc_dimensions") in (None, pbc_dimensions)
        and existing.get("target_system_fingerprint")
        in (None, target_system_fingerprint)
        and resolve_package_audit_path(
            package_dir,
            existing.get("raw_pdb") or raw.get("raw_pdb"),
            fallback=raw_pdb,
        )
        == raw_pdb
        and raw_pdb.is_file()
        and topology is not None
        and topology.is_file()
        and coordinates is not None
        and coordinates.is_file()
        and published_topology.is_file()
        and published_coordinates.is_file()
        and published_bundle.get("accepted")
        and bundle_migration.get("accepted")
        and int(existing.get("missing_params", -1)) == 0
        and provenance_compatible
    )
    if not compatible:
        return None
    runtime = {
        **existing,
        "raw_pdb": str(raw_pdb),
        "topology": str(topology),
        "coordinates": str(coordinates),
        "pbc_dimensions": pbc_dimensions,
        "target_system_fingerprint": target_system_fingerprint,
        "resume_semantics_version": RESUME_SEMANTICS_VERSION,
        "resume_status": "valid" if provenance else "migrated_valid",
        "reused_existing_completed_stage": True,
        "reused_existing_audit": str(audit_path),
        "resume_provenance": current,
        "published_topology": str(published_topology),
        "published_coordinates": str(published_coordinates),
        "topology_bundle_policy_version": TOPOLOGY_BUNDLE_POLICY_VERSION,
        "topology_bundle_resume_migration": bundle_migration,
    }
    recorded = {
        **runtime,
        "raw_pdb": package_audit_path(package_dir, raw_pdb),
        "topology": package_audit_path(package_dir, topology),
        "coordinates": package_audit_path(package_dir, coordinates),
        "published_topology": package_audit_path(package_dir, published_topology),
        "published_coordinates": package_audit_path(
            package_dir, published_coordinates
        ),
    }
    write_json(audit_path, recorded)
    return runtime


def _record_topology_gate_resume_provenance(
    package_dir: Path,
    topology_gate: dict[str, Any],
    *,
    raw: dict[str, Any],
    pbc_dimensions: str,
    target_system_fingerprint: str,
) -> dict[str, Any]:
    raw_pdb = Path(str(raw["raw_pdb"])).resolve()
    topology = Path(str(topology_gate["topology"])).resolve()
    coordinates = Path(str(topology_gate["coordinates"])).resolve()
    published_topology = Path(
        str(topology_gate.get("published_topology") or raw_pdb.parent / "topol.top")
    ).resolve()
    published_coordinates = Path(
        str(
            topology_gate.get("published_coordinates")
            or raw_pdb.parent / "conf.gro"
        )
    ).resolve()
    published_bundle = inspect_topology_bundle(published_topology)
    if not published_bundle["accepted"]:
        raise RuntimeError(
            "published_gromacs_topology_bundle_incomplete: "
            f"missing={len(published_bundle['missing_include_files'])} "
            f"unsafe={len(published_bundle['unsafe_include_paths'])}"
        )
    provenance = {
        "raw_pdb_sha256": _sha256(raw_pdb),
        "topology_sha256": _sha256(topology),
        "topology_semantic_sha256": topology_semantic_sha256(topology),
        "coordinates_sha256": _sha256(coordinates),
        "published_topology_sha256": _sha256(published_topology),
        "published_coordinates_sha256": _sha256(published_coordinates),
        "published_topology_bundle_sha256": published_bundle["bundle_sha256"],
        "published_topology_bundle_files": published_bundle["files"],
    }
    runtime = {
        **topology_gate,
        "raw_pdb": str(raw_pdb),
        "topology": str(topology),
        "coordinates": str(coordinates),
        "pbc_dimensions": pbc_dimensions,
        "target_system_fingerprint": target_system_fingerprint,
        "resume_semantics_version": RESUME_SEMANTICS_VERSION,
        "resume_status": "valid",
        "resume_provenance": provenance,
        "published_topology": str(published_topology),
        "published_coordinates": str(published_coordinates),
        "topology_bundle_policy_version": TOPOLOGY_BUNDLE_POLICY_VERSION,
    }
    recorded = {
        **runtime,
        "raw_pdb": package_audit_path(package_dir, raw_pdb),
        "topology": package_audit_path(package_dir, topology),
        "coordinates": package_audit_path(package_dir, coordinates),
        "published_topology": package_audit_path(package_dir, published_topology),
        "published_coordinates": package_audit_path(
            package_dir, published_coordinates
        ),
    }
    write_json(package_dir / "copolymer_topology_audit.json", recorded)
    system = str(recorded.get("system", ""))
    if system:
        write_json(
            package_dir
            / f"system{system}_current_resp_topology_parameter_probe_audit.json",
            recorded,
        )
    return runtime


def _runtime_command_provenance(
    package_dir: Path, payload: dict[str, Any]
) -> dict[str, Any]:
    """Collect executed MD commands and rank-affinity evidence into one audit."""
    gromacs: list[list[str]] = []
    lammps: list[list[str]] = []
    mpiexec: list[list[str]] = []
    seen: set[tuple[str, ...]] = set()

    def visit(value: Any) -> None:
        if isinstance(value, dict):
            for child in value.values():
                visit(child)
            return
        if isinstance(value, list):
            if value and all(isinstance(item, str) for item in value):
                command = [str(item) for item in value]
                key = tuple(command)
                if key not in seen:
                    seen.add(key)
                    basenames = [Path(item).name for item in command]
                    if "mdrun" in command:
                        gromacs.append(command)
                    if any(name.startswith("lmp") for name in basenames):
                        lammps.append(command)
                    if basenames and basenames[0] in {"mpiexec", "mpirun", "orterun"}:
                        mpiexec.append(command)
            else:
                for child in value:
                    visit(child)

    visit(payload)
    affinity_audits: list[dict[str, Any]] = []
    candidates = sorted(package_dir.rglob("*affinity_audit.json"))
    candidates.extend(sorted(package_dir.rglob("lammps_stage_audit.json")))
    for path in dict.fromkeys(candidates):
        try:
            record = read_json(path)
        except (OSError, ValueError, json.JSONDecodeError):
            continue
        affinity = record.get("affinity_audit", record)
        records = affinity.get("records", []) if isinstance(affinity, dict) else []
        if not records and not (
            isinstance(affinity, dict)
            and ("selected_cpu_ids" in affinity or "observed_cpu_ids" in affinity)
        ):
            continue
        affinity_audits.append(
            {
                "path": str(path),
                "accepted": affinity.get("accepted"),
                "expected_rank_count": affinity.get("expected_rank_count"),
                "observed_rank_count": affinity.get("observed_rank_count"),
                "selected_cpu_ids": affinity.get("selected_cpu_ids"),
                "observed_cpu_ids": affinity.get("observed_cpu_ids"),
                "rank_cpus_allowed_list": [
                    {
                        "global_rank": row.get("global_rank"),
                        "local_rank": row.get("local_rank"),
                        "pid": row.get("pid"),
                        "selected_cpu": row.get("selected_cpu"),
                        "cpus_allowed_list": row.get("cpus_allowed"),
                    }
                    for row in records
                ],
            }
        )
    return {
        "gromacs_mdrun_commands": gromacs,
        "lammps_commands": lammps,
        "mpiexec_commands": mpiexec,
        "lammps_rank_affinity_audits": affinity_audits,
    }


def _finalize_runtime_resource_audit(
    package_dir: Path,
    runtime_resources: dict[str, Any],
    completion: dict[str, Any],
) -> dict[str, Any]:
    finalized = {
        **runtime_resources,
        "finalized_at": utc_timestamp(),
        "actual_commands": _runtime_command_provenance(package_dir, completion),
    }
    write_json(package_dir / "runtime_resources.json", finalized)
    completion["runtime_resources"] = finalized
    return completion


def run_one_system(
    system: str,
    *,
    run_root: Path = DEFAULT_RUN_ROOT,
    chains: int = 10,
    cus_per_chain: int = 150,
    crosslinks: int = 120,
    box_height_nm: float = 12.0,
    candidate_index: int = 0,
    candidate_count: int = 1,
    execute_topology: bool = False,
    execute_cleanup: bool = False,
    execute_formal_annealing: bool = False,
    anneal_until_energy_saturated: bool = False,
    annealing_energy_search_options: dict[str, Any] | None = None,
    execute_first_relaxation: bool | None = None,
    min_successful_candidates: int = 3,
    uniformity_report_only: bool = False,
    gmx_executable: str | None = None,
    lammps_command: str | None = None,
    lammps_cpu_command: str | None = None,
    mpiexec_command: str | None = None,
    lammps_acceleration: str = "auto",
    lammps_gpu_id: int = 0,
    lammps_gpu_architecture: str | None = None,
    request_gpu: bool = True,
    gromacs_ntomp: int = 8,
    lammps_ranks: int = 8,
    runtime_resource_options: dict[str, Any] | None = None,
    package_dir_override: Path | None = None,
    source_package: Path | None = None,
    target_run_dir: Path | None = None,
    original_cli_tokens: tuple[str, ...] = (),
    geometry_mode: str = "dry_2d_membrane",
    box_nm: tuple[float, float, float] | None = None,
    selector_distance_policy: str = "window",
    selector_distance_window_A: tuple[float, float] = DEFAULT_SELECTOR_DISTANCE_WINDOW_A,
    bulk3d_strict_pair_cap: int | None = None,
) -> dict[str, Any]:
    source = (
        source_package.resolve()
        if source_package is not None
        else SOURCE_PACKAGES[system]
    )
    package_dir = (
        package_dir_override.resolve()
        if package_dir_override is not None
        else run_root / f"system{system}" / "package"
    )
    resource_request = runtime_resource_options or {
        "requested_gromacs_ntomp": gromacs_ntomp,
        "effective_gromacs_ntomp": gromacs_ntomp,
        "gromacs_ntmpi": 1,
        "gromacs_resource_source": "python_api",
        "legacy_annealing_ntomp": None,
        "requested_lammps_ranks": lammps_ranks,
        "effective_lammps_ranks": lammps_ranks,
        "lammps_threads_per_rank": 1,
        "lammps_resource_source": "python_api",
    }
    runtime_resources = validate_build_resources(resource_request)
    runtime_resources.update(
        {
            "created_at": utc_timestamp(),
            "phase": "build_runtime_resource_contract",
            "geometry_mode": geometry_mode,
            "original_cli_tokens": list(original_cli_tokens),
        }
    )
    if not runtime_resources["accepted"]:
        package_dir.mkdir(parents=True, exist_ok=True)
        write_json(package_dir / "runtime_resources.json", runtime_resources)
        blocked = {
            "created_at": utc_timestamp(),
            "phase": "build_runtime_resource_validation",
            "system": system,
            "accepted": False,
            "blocked": True,
            "blocker": "requested_resources_exceed_parent_cpu_affinity",
            "package_dir": str(package_dir),
            "runtime_resources": runtime_resources,
            "remaining_required_gates": ["runtime_resource_validation"],
        }
        write_json(
            package_dir
            / (
                "bulk3d_completion_audit.json"
                if geometry_mode == "periodic_3d_bulk"
                else "dry2d_completion_audit.json"
            ),
            blocked,
        )
        return blocked
    gromacs_ntomp = int(runtime_resources["effective_gromacs_ntomp"])
    lammps_ranks = int(
        runtime_resources.get("effective_lammps_cpu_ranks")
        or runtime_resources["effective_lammps_ranks"]
    )
    lammps_gpu_ranks = int(runtime_resources.get("effective_lammps_gpu_ranks", 1))
    lammps_kokkos_threads = int(
        runtime_resources.get("effective_lammps_kokkos_threads", 1)
    )
    cleanup_jobs = int(runtime_resources["effective_cleanup_jobs"])
    annealing_energy_search_options = dict(
        annealing_energy_search_options or {}
    )
    annealing_energy_search_options["ntomp"] = gromacs_ntomp
    completed = _reuse_completed_candidate(
        package_dir / "dry2d_completion_audit.json",
        system=system,
        candidate_index=candidate_index,
        chains=chains,
        cus_per_chain=cus_per_chain,
        crosslinks=crosslinks,
        box_height_nm=box_height_nm,
        box_nm=box_nm,
        uniformity_report_only=uniformity_report_only,
        selector_distance_policy=selector_distance_policy,
        selector_distance_window_A=selector_distance_window_A,
    )
    if completed is not None:
        previous_resources = completed.get("runtime_resources", {})
        runtime_resources["reused_existing_completed_stage"] = True
        runtime_resources["resource_settings_changed_on_reuse"] = bool(
            previous_resources.get("effective_gromacs_ntomp")
            not in (None, gromacs_ntomp)
            or previous_resources.get("effective_lammps_ranks")
            not in (None, lammps_ranks)
        )
        write_json(package_dir / "runtime_resources.json", runtime_resources)
        return completed

    package_was_initialized = (package_dir / "normalized_chemical_input.json").is_file()
    reuse: dict[str, Any] | None = None
    if not package_was_initialized:
        # A new run has no historical artifacts to protect and needs chemistry
        # metadata before its target fingerprint can be constructed.
        reuse = _copy_required_package(source, package_dir, system=system)
    normalized = read_json(package_dir / "normalized_chemical_input.json")
    ordinary_mode = normalized.get("polymer_mode") == "ordinary_polymer"
    bulk3d_mode = geometry_mode == "periodic_3d_bulk"
    pbc_dimensions = "xyz" if bulk3d_mode else "xy"
    completion_path = package_dir / (
        "bulk3d_completion_audit.json" if bulk3d_mode else "dry2d_completion_audit.json"
    )
    requested_crosslink_stages = {
        "execute_topology": bool(execute_topology),
        "execute_cleanup": bool(execute_cleanup),
        "execute_formal_annealing": bool(execute_formal_annealing),
        "anneal_until_energy_saturated": bool(anneal_until_energy_saturated),
    }
    if ordinary_mode:
        execute_topology = False
        execute_formal_annealing = False
    elif anneal_until_energy_saturated and not execute_formal_annealing:
        raise ValueError(
            "anneal_until_energy_saturated requires execute_formal_annealing"
        )
    contract_run_dir = (
        target_run_dir.resolve()
        if target_run_dir is not None
        else package_dir.parent.resolve()
    )
    target = build_target_system(
        package_dir,
        chains=chains,
        cus_per_chain=cus_per_chain,
        crosslinks=crosslinks,
        system_label=system,
        box_height_nm=box_height_nm,
        geometry_mode=geometry_mode,
        box_lengths_nm=box_nm,
    )
    validated_first_em = MAINLINE_ROOT / "configs" / (
        "first_bulk3d_opt.mdp" if bulk3d_mode else "first_dry_opt.mdp"
    )
    validated_first_anneal = MAINLINE_ROOT / "configs" / (
        "first_bulk3d_annealing_11ns.mdp"
        if bulk3d_mode
        else "first_dry_annealing_11ns.mdp"
    )
    resume_plan = build_dry2d_resume_plan(
        package_dir,
        expected_target_fingerprint=target.fingerprint,
        chains=target.chains,
        cus_per_chain=target.cus_per_chain,
        crosslinks=target.crosslinks,
        expected_counterions=target.expected_counterions,
        expected_counterion_species=target.counterion_species,
        candidate_index=candidate_index,
        geometry_mode=geometry_mode,
        target_box_height_nm=(None if bulk3d_mode else target.box_height_nm),
        expected_em_mdp=validated_first_em,
        expected_anneal_mdp=validated_first_anneal,
        execute_topology=execute_topology,
        execute_cleanup=execute_cleanup,
        execute_formal_annealing=execute_formal_annealing,
        anneal_until_energy_saturated=anneal_until_energy_saturated,
    )
    if not resume_plan["accepted"]:
        completion = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_resume_preflight",
            "system": system,
            "accepted": False,
            "blocked": True,
            "blocker": resume_plan["blocker"],
            "package_dir": str(package_dir),
            "source_package": str(source),
            "expected_target_system": {
                **target.core_payload,
                "target_fingerprint": target.fingerprint,
            },
            "resume_plan": resume_plan,
            "remaining_required_gates": ["resume_plan_target_compatibility"],
        }
        blocked_path = package_dir / "dry2d_resume_blocked_audit.json"
        write_json(blocked_path, completion)
        completion["resume_blocked_audit"] = str(blocked_path)
        if not completion_path.is_file():
            write_json(completion_path, completion)
        else:
            completion["preserved_existing_completion_audit"] = str(
                completion_path
            )
        return completion
    resume_stage_actions = {
        str(row["stage"]): str(row.get("action") or "rerun")
        for row in resume_plan.get("stages", [])
    }
    reuse_post_cleanup_terminal = (
        resume_stage_actions.get("final_gromacs_em_and_qc")
        in {"reuse", "migrate_then_reuse"}
        and resume_stage_actions.get("counterion_insertion")
        == "reuse_downstream_terminal"
        and resume_stage_actions.get("post_crosslink_lammps_cleanup")
        == "reuse_downstream_terminal"
    )
    cleanup_runtime_required = bool(execute_cleanup and not reuse_post_cleanup_terminal)
    if reuse is None:
        # Existing run directories are not staged or otherwise mutated until
        # the complete resume decision has been written and accepted.
        reuse = _copy_required_package(source, package_dir, system=system)
    write_json(package_dir / "runtime_resources.json", runtime_resources)
    target_payload = write_target_system(
        package_dir,
        contract_run_dir,
        target,
        source_package=source,
        original_cli_tokens=original_cli_tokens,
    )
    chains = target.chains
    cus_per_chain = target.cus_per_chain
    crosslinks = target.crosslinks
    target_stage_audits: dict[str, Any] = {}

    first_relaxation_requested = (
        bool(
            ordinary_mode
            or bulk3d_mode
            or execute_cleanup
            or execute_formal_annealing
        )
        if execute_first_relaxation is None
        else execute_first_relaxation
    )
    runtime_requirements = {
        "gmx": bool(
            execute_topology
            or execute_cleanup
            or execute_formal_annealing
            or first_relaxation_requested
        ),
        "lammps": cleanup_runtime_required,
        "mpiexec": cleanup_runtime_required,
    }
    runtime_tools = resolve_md_runtime(
        gmx=gmx_executable,
        lammps=lammps_command,
        mpiexec=mpiexec_command,
    )
    cpu_lammps_tool = (
        resolve_executable("lammps", lammps_cpu_command)
        if lammps_cpu_command
        else None
    )
    runtime_tools["tools"]["lammps_cpu"] = cpu_lammps_tool or {
        "key": "lammps_cpu",
        "requested": None,
        "available": False,
        "executable": None,
        "origin": "not_configured",
    }
    runtime_tools["created_at"] = utc_timestamp()
    runtime_tools["phase"] = "dry2d_runtime_executable_resolution"
    runtime_tools["requirements"] = runtime_requirements
    runtime_tools["missing_required_tools"] = [
        key
        for key, required in runtime_requirements.items()
        if required and not runtime_tools["tools"][key]["available"]
    ]
    managed_membership = {
        key: bool(runtime_tools["tools"][key]["within_managed_environment"])
        for key in ("lammps", "mpiexec")
    }
    runtime_tools["compatibility_failures"] = []
    if (
        cleanup_runtime_required
        and any(managed_membership.values())
        and (
            not all(managed_membership.values())
            or not runtime_tools["lammps_mpiexec_same_prefix"]
        )
    ):
        runtime_tools["compatibility_failures"].append(
            "lammps_and_mpiexec_mixed_between_active_environment_and_host"
        )
    runtime_tools["accepted"] = not (
        runtime_tools["missing_required_tools"]
        or runtime_tools["compatibility_failures"]
    )
    write_json(package_dir / "runtime_executables_audit.json", runtime_tools)
    resolved_gmx = (
        runtime_tools["tools"]["gmx"]["executable"] or gmx_executable or "gmx"
    )
    resolved_lammps = (
        runtime_tools["tools"]["lammps"]["executable"] or lammps_command
    )
    resolved_lammps_cpu = (
        cpu_lammps_tool["executable"] if cpu_lammps_tool else None
    )
    resolved_mpiexec = (
        runtime_tools["tools"]["mpiexec"]["executable"]
        or mpiexec_command
        or "mpiexec"
    )
    if cleanup_runtime_required and resolved_lammps:
        acceleration_probe_executable = (
            resolved_lammps_cpu
            if lammps_acceleration == "cpu" and resolved_lammps_cpu
            else resolved_lammps
        )
        lammps_capabilities = probe_lammps_acceleration(
            acceleration_probe_executable,
            expected_gpu_architecture=lammps_gpu_architecture,
            runtime_mode=lammps_acceleration,
        )
        lammps_acceleration_plan = select_lammps_acceleration(
            lammps_acceleration,
            lammps_capabilities,
            cpu_ranks=lammps_ranks,
            gpu_ranks=lammps_gpu_ranks,
            kokkos_threads=lammps_kokkos_threads,
            gpu_id=lammps_gpu_id,
        )
        if (
            lammps_acceleration == "auto"
            and lammps_acceleration_plan.get("selected") == "cpu"
            and resolved_lammps_cpu
            and resolved_lammps_cpu != acceleration_probe_executable
        ):
            cpu_capabilities = probe_lammps_acceleration(
                resolved_lammps_cpu,
                expected_gpu_architecture=lammps_gpu_architecture,
                runtime_mode="cpu",
            )
            lammps_acceleration_plan = select_lammps_acceleration(
                "cpu",
                cpu_capabilities,
                cpu_ranks=lammps_ranks,
                gpu_ranks=lammps_gpu_ranks,
                kokkos_threads=lammps_kokkos_threads,
                gpu_id=lammps_gpu_id,
            )
            lammps_acceleration_plan["requested"] = "auto"
            lammps_acceleration_plan["fallback_reason"] = (
                "primary_lammps_has_no_usable_gpu_path_using_configured_cpu_binary"
            )
            if cpu_capabilities.get("cuda_linked") is True:
                lammps_acceleration_plan["accepted"] = False
                lammps_acceleration_plan["blocker"] = (
                    "lammps_auto_cpu_selection_requires_explicit_cpu_mode_or_"
                    "cpu_only_executable"
                )
        lammps_acceleration_plan["primary_lammps_executable"] = resolved_lammps
        lammps_acceleration_plan["cpu_fallback_executable"] = resolved_lammps_cpu
        runtime_tools["lammps_acceleration"] = lammps_acceleration_plan
        if not lammps_acceleration_plan["accepted"]:
            runtime_tools["compatibility_failures"].append(
                str(lammps_acceleration_plan["blocker"])
            )
            runtime_tools["accepted"] = False
        write_json(package_dir / "runtime_executables_audit.json", runtime_tools)
    if not runtime_tools["accepted"]:
        completion = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_integrated_system_completion",
            "system": system,
            "accepted": False,
            "blocked": True,
            "blocker": "runtime_executable_resolution_or_compatibility",
            "package_dir": str(package_dir),
            "source_package": str(source),
            "target_system": target_payload,
            "runtime_executables": runtime_tools,
            "remaining_required_gates": ["runtime_executable_resolution"],
        }
        write_json(completion_path, completion)
        return completion

    def verify_target(stage: str) -> None:
        target_stage_audits[stage] = audit_target_system_stage(
            package_dir,
            stage=stage,
            expected_fingerprint=target.fingerprint,
        )

    bonded_coverage_gate = run_dry2d_bonded_coverage_gate(package_dir)
    if not bonded_coverage_gate["accepted"]:
        completion = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_integrated_system_completion",
            "system": system,
            "accepted": False,
            "blocked": True,
            "blocker": "pre_dynamics_bonded_parameter_coverage",
            "package_dir": str(package_dir),
            "source_package": str(source),
            "target_system": target_payload,
            "runtime_executables": runtime_tools,
            "chains": chains,
            "cus_per_chain": cus_per_chain,
            "crosslinks": crosslinks,
            "counterions_required": target.expected_counterions,
            "candidate_index": candidate_index,
            "rtp_forcefield_reuse": reuse,
            "bonded_coverage_gate": bonded_coverage_gate,
            "remaining_required_gates": [
                "pre_dynamics_bonded_parameter_coverage",
                "uncrosslinked_dry_build",
                "first_dry_relaxation",
                "balanced_selector",
                "topology_and_cleanup",
                "formal_annealing_and_final_qc",
            ],
        }
        write_json(completion_path, completion)
        return completion

    verify_target("uncrosslinked_build")
    # Candidate variants compare crosslink-network selections on one common,
    # fully relaxed dry source membrane.  Packing variability is a separate
    # ensemble dimension and must not be coupled to selector candidate_index.
    packing_candidate_index = 0
    unlinked = build_uncrosslinked_dry_membrane(
        package_dir,
        chains=chains,
        cus_per_chain=cus_per_chain,
        box_height_nm=target.box_height_nm,
        candidate_index=packing_candidate_index,
        geometry_mode=geometry_mode,
        box_nm=box_nm,
        target_system_fingerprint=target.fingerprint,
    )
    if execute_first_relaxation is None:
        execute_first_relaxation = bool(
            ordinary_mode
            or bulk3d_mode
            or execute_cleanup
            or execute_formal_annealing
        )
    verify_target("first_dry_relaxation")
    first_relax = write_first_relaxation_plan(
        package_dir,
        unlinked_audit=unlinked,
        execute=execute_first_relaxation,
        gmx_executable=resolved_gmx,
        ntomp=gromacs_ntomp,
        request_gpu=request_gpu,
        initial_cleanup_contract=(
            CleanupContract(
                profile=CleanupProfile.INITIAL_PACKED_SOURCE,
                expected_component_count=chains,
                crosslinker_resname=None,
            )
            if execute_cleanup
            else None
        ),
        cleanup_system=system,
        cleanup_jobs=cleanup_jobs,
        lammps_command=resolved_lammps,
        lammps_cpu_command=resolved_lammps_cpu,
        mpiexec_command=resolved_mpiexec,
        lammps_acceleration=lammps_acceleration,
        lammps_gpu_id=lammps_gpu_id,
        lammps_gpu_architecture=lammps_gpu_architecture,
        lammps_ranks=lammps_ranks,
        lammps_gpu_ranks=lammps_gpu_ranks,
        lammps_kokkos_threads=lammps_kokkos_threads,
        geometry_mode=geometry_mode,
        target_box_height_nm=(None if bulk3d_mode else target.box_height_nm),
        expected_target_fingerprint=target.fingerprint,
    )
    source_cleanup: dict[str, Any] = {
        "executed": False,
        "accepted": False,
        "required": bool(execute_cleanup),
        "reason_not_executed": (
            "Source cleanup was not requested."
            if not execute_cleanup
            else "First dry relaxation did not produce an accepted source."
        ),
    }
    if execute_cleanup and first_relax.get("accepted"):
        cleanup_profile = (
            CleanupProfile.NON_CROSSLINKED_FINAL
            if ordinary_mode
            else CleanupProfile.PRE_CROSSLINK_SOURCE
        )
        source_cleanup = run_cleanup_profile(
            package_dir,
            source_gro=_resolve_package_audit_path(
                package_dir, str(first_relax["relaxed_structure"])
            ),
            source_topology=_resolve_package_audit_path(
                package_dir, str(first_relax["relaxed_topology"])
            ),
            system=system,
            contract=CleanupContract(
                profile=cleanup_profile,
                expected_component_count=chains,
                crosslinker_resname=None,
            ),
            gmx_executable=resolved_gmx,
            jobs=cleanup_jobs,
            ntomp=gromacs_ntomp,
            request_gpu=request_gpu,
            lammps_command=resolved_lammps,
            lammps_cpu_command=resolved_lammps_cpu,
            mpiexec_command=resolved_mpiexec,
            lammps_acceleration=lammps_acceleration,
            lammps_gpu_id=lammps_gpu_id,
            lammps_gpu_architecture=lammps_gpu_architecture,
            lammps_ranks=lammps_ranks,
            lammps_gpu_ranks=lammps_gpu_ranks,
            lammps_kokkos_threads=lammps_kokkos_threads,
            pbc_dimensions=pbc_dimensions,
            target_box_height_nm=(
                target.box_height_nm if pbc_dimensions == "xy" else None
            ),
            required_resume_action=resume_stage_actions.get(
                "pre_crosslink_cleanup"
            ),
        )
        if source_cleanup.get("accepted"):
            first_relax = {
                **first_relax,
                "selection_structure": source_cleanup["final_structure"],
                "selection_topology": source_cleanup["final_topology"],
                "source_cleanup_profile": cleanup_profile.value,
            }
            write_json(package_dir / "first_dry_relaxation_audit.json", first_relax)
    if ordinary_mode:
        final_annealing: dict[str, Any] = {
            "executed": False,
            "accepted": False,
            "required": bool(anneal_until_energy_saturated),
            "reason_not_executed": (
                "Adaptive final annealing was not requested."
                if not anneal_until_energy_saturated
                else "Accepted non-crosslinked cleanup is required."
            ),
        }
        if anneal_until_energy_saturated and source_cleanup.get("accepted"):
            from .final_membrane_annealing import run_non_crosslinked_final_annealing

            final_annealing = run_non_crosslinked_final_annealing(
                package_dir,
                cleanup_audit=source_cleanup,
                system=system,
                chains=chains,
                gmx_executable=resolved_gmx,
                request_gpu=request_gpu,
                options=annealing_energy_search_options,
            )
        verify_target("ordinary_dry_output")
        ordinary_completion = complete_ordinary_dry2d(
            package_dir,
            system=system,
            source_package=source,
            target_payload=target_payload,
            target_stage_audits=target_stage_audits,
            runtime_tools=runtime_tools,
            reuse=reuse,
            bonded_coverage_gate=bonded_coverage_gate,
            unlinked=unlinked,
            first_relax=first_relax,
            source_cleanup=source_cleanup,
            final_annealing=final_annealing,
            final_annealing_required=anneal_until_energy_saturated,
            chains=chains,
            cus_per_chain=cus_per_chain,
            requested_crosslink_stages=requested_crosslink_stages,
        )
        ordinary_completion = _finalize_runtime_resource_audit(
            package_dir, runtime_resources, ordinary_completion
        )
        write_json(completion_path, ordinary_completion)
        return ordinary_completion
    if execute_cleanup and not source_cleanup.get("accepted"):
        completion = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_integrated_system_completion",
            "system": system,
            "polymer_mode": "crosslinked_polymer",
            "accepted": False,
            "blocked": True,
            "blocker": "pre_crosslink_source_cleanup",
            "package_dir": str(package_dir),
            "source_package": str(source),
            "target_system": target_payload,
            "runtime_executables": runtime_tools,
            "bonded_coverage_gate": bonded_coverage_gate,
            "uncrosslinked_dry_build": unlinked,
            "first_dry_relaxation": first_relax,
            "pre_crosslink_source_cleanup": source_cleanup,
            "remaining_required_gates": [
                "pre_crosslink_source_cleanup",
                "balanced_selector",
                "topology_and_cleanup",
                "formal_annealing_and_final_qc",
            ],
        }
        write_json(completion_path, completion)
        return completion
    verify_target("balanced_selector")
    selector = resolve_membrane_plan(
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
    copied_candidate_files = _copy_plan_outputs_to_goal_names(package_dir)
    if selector.get("accepted_as_selector_plan"):
        raw = _reuse_all_atom_raw_build(
            package_dir,
            selector=selector,
            chains=chains,
            cus_per_chain=cus_per_chain,
            crosslinks=crosslinks,
            candidate_index=candidate_index,
            geometry_mode=geometry_mode,
            target_system_fingerprint=target.fingerprint,
        )
        if raw is None:
            verify_target("reaction_application")
            raw = build_all_atom_membrane(
                package_dir,
                chains=chains,
                cus_per_chain=cus_per_chain,
                crosslinks=crosslinks,
                candidate_index=candidate_index,
                geometry_mode=geometry_mode,
                selector_distance_policy=selector_distance_policy,
                selector_distance_window_A=selector_distance_window_A,
                selector_plan=selector,
            )
            if raw.get("success"):
                raw = _record_raw_build_resume_provenance(
                    package_dir,
                    raw,
                    selector,
                    target_system_fingerprint=target.fingerprint,
                )
    else:
        raw = {
            "created_at": utc_timestamp(),
            "phase": "cu_state_full_2d_all_atom_raw_build",
            "success": False,
            "full_all_atom_membrane_built": False,
            "blocked": True,
            "blocker": "Rejected dry2d crosslink selector plan; refusing to build stretched-linker raw model.",
            "selector_plan_audit": str(package_dir / "membrane_build_audit.json"),
        }
        write_json(package_dir / "full_raw_build_audit.json", raw)
    pre_qc = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_pre_relaxation_qc_placeholder",
        "accepted": False,
        "executed": False,
        "reason": (
            "Pre-relaxation geometry QC requires topology/specbond generation. "
            "Run this dry2d-integrated command with --execute-topology and then "
            "the cleanup loop to populate full QC metrics."
        ),
        "raw_build_success": raw.get("success"),
        "expected_crosslinks": crosslinks,
        "expected_counterions": target.expected_counterions,
    }
    existing_pre_qc_path = package_dir / "pre_relaxation_qc.json"
    if existing_pre_qc_path.is_file():
        existing_pre_qc = read_json(existing_pre_qc_path)
        if existing_pre_qc.get("executed"):
            pre_qc = {
                **existing_pre_qc,
                "reused_existing_audit": str(existing_pre_qc_path),
            }
    else:
        write_json(existing_pre_qc_path, pre_qc)

    topology = _reuse_topology_gate(
        package_dir,
        raw=raw,
        system=system,
        expected_counterions=target.expected_counterions,
        pbc_dimensions=pbc_dimensions,
        target_system_fingerprint=target.fingerprint,
    ) or {"executed": False, "success": False}
    counterions: dict[str, Any] = {"executed": False, "passed": False}
    cleanup: dict[str, Any] = {"executed": False, "accepted": False}
    existing_topology_path = package_dir / "copolymer_topology_audit.json"
    if (
        not topology.get("success")
        and not execute_topology
        and existing_topology_path.is_file()
    ):
        existing_topology = read_json(existing_topology_path)
        if existing_topology.get("success"):
            topology = {
                **existing_topology,
                "executed": True,
                "reused_existing_audit": str(existing_topology_path),
            }
    existing_neutral_path = package_dir / "neutral_final_validation_audit.json"
    if existing_neutral_path.is_file():
        existing_neutral = read_json(existing_neutral_path)
        existing_counterions = existing_neutral.get("counterions", {})
        if existing_neutral.get("accepted") and existing_counterions.get("passed"):
            counterions = {
                "executed": True,
                "passed": True,
                **existing_counterions,
                "reused_existing_audit": str(existing_neutral_path),
            }
    existing_cleanup_summary = package_dir / "cleanup_loop_summary.csv"
    if existing_cleanup_summary.is_file():
        cleanup_rows = read_csv_rows(existing_cleanup_summary)
        if cleanup_rows:
            cleanup = {
                "executed": True,
                "accepted": str(cleanup_rows[0].get("accepted", "")).lower() == "true",
                "summary_csv": str(existing_cleanup_summary),
                "row": cleanup_rows[0],
                "reused_existing_audit": str(existing_cleanup_summary),
            }
    if execute_topology and raw.get("success") and not topology.get("success"):
        verify_target("topology_gate")
        topology = run_cu_state_topology_gate(
            package_dir,
            raw,
            system=system,
            gmx_executable=resolved_gmx,
            pbc_dimensions=pbc_dimensions,
        )
        if topology.get("success"):
            topology = _record_topology_gate_resume_provenance(
                package_dir,
                topology,
                raw=raw,
                pbc_dimensions=pbc_dimensions,
                target_system_fingerprint=target.fingerprint,
            )
    counterion_resume_action = resume_stage_actions.get("counterion_insertion")
    if (
        not reuse_post_cleanup_terminal
        and counterion_resume_action == "validate_downstream_checkpoint"
    ):
        if resume_stage_actions.get("post_crosslink_lammps_cleanup") != (
            "validate_downstream_checkpoint"
        ):
            raise RuntimeError(
                "accepted_resume_plan_runtime_mismatch: counterion insertion "
                "can be superseded only by the same trusted downstream geometry "
                "checkpoint that supersedes post-crosslink LAMMPS"
            )
        counterions = {
            "executed": False,
            "passed": True,
            "resume_status": "superseded_pending_validation",
            "resume_action_consumed": counterion_resume_action,
            "expected_counterion_count": target.expected_counterions,
            "validation_deferred_to": "atomic_geometry_checkpoint_fresh_qc",
        }
    elif (
        not reuse_post_cleanup_terminal
        and (execute_topology or execute_cleanup)
        and topology.get("success")
    ):
        verify_target("counterion_insertion_before_cleanup")
        counterions = add_chloride_counterions_with_retries(
            package_dir,
            topology,
            system=system,
            count=target.expected_counterions,
            pbc_dimensions=pbc_dimensions,
            required_resume_action=counterion_resume_action,
            counterion_species=target.counterion_species,
        )
        if counterions.get("passed"):
            pre_qc = run_pre_relaxation_qc(
                package_dir,
                topology,
                pbc_dimensions=pbc_dimensions,
            )
    if (
        not reuse_post_cleanup_terminal
        and execute_cleanup
        and topology.get("success")
        and counterions.get("passed")
    ):
        verify_target("cleanup")
        post_crosslink_workdir = Path(topology["coordinates"]).resolve().parents[1]
        cleanup = run_cleanup_profile(
            package_dir,
            source_gro=post_crosslink_workdir / "conf.gro",
            source_topology=post_crosslink_workdir / "topol.top",
            system=system,
            contract=CleanupContract(
                profile=CleanupProfile.POST_CROSSLINK_PRODUCT,
                expected_component_count=1,
                excluded_resnames=_counterion_resnames(
                    target.expected_counterions,
                    target.counterion_species,
                ),
                crosslinker_resname="XLK",
                expected_crosslinker_external_bonds=2,
            ),
            gmx_executable=resolved_gmx,
            jobs=cleanup_jobs,
            ntomp=gromacs_ntomp,
            request_gpu=request_gpu,
            lammps_command=resolved_lammps,
            lammps_cpu_command=resolved_lammps_cpu,
            mpiexec_command=resolved_mpiexec,
            lammps_acceleration=lammps_acceleration,
            lammps_gpu_id=lammps_gpu_id,
            lammps_gpu_architecture=lammps_gpu_architecture,
            lammps_ranks=lammps_ranks,
            lammps_gpu_ranks=lammps_gpu_ranks,
            lammps_kokkos_threads=lammps_kokkos_threads,
            pbc_dimensions=pbc_dimensions,
            target_box_height_nm=(
                target.box_height_nm if pbc_dimensions == "xy" else None
            ),
            resume_stage_actions=resume_stage_actions,
            expected_counterion_count=target.expected_counterions,
            expected_counterion_species=target.counterion_species,
        )
        covalent_final = read_json(package_dir / "final_qc.json")
        if cleanup.get("accepted") or covalent_final.get("accepted"):
            verify_target("counterion_post_cleanup_validation")
            neutral_final = run_counterion_final_validation(
                package_dir,
                topology,
                system=system,
                count=target.expected_counterions,
                gmx_executable=resolved_gmx,
                ntomp=gromacs_ntomp,
                pbc_dimensions=pbc_dimensions,
                source_gro_override=Path(str(cleanup["final_structure"])),
                source_topology_override=Path(str(cleanup["final_topology"])),
                counterion_species=target.counterion_species,
            )
            counterions = {
                "executed": True,
                "passed": bool(neutral_final.get("counterions", {}).get("passed")),
                **neutral_final.get("counterions", {}),
            }
    elif execute_cleanup and not reuse_post_cleanup_terminal:
        cleanup = {
            "executed": False,
            "accepted": False,
            "blocked": True,
            "blocker": (
                "Topology or pre-cleanup counterion gate did not pass; cleanup was not executed."
            ),
        }
    final_qc_path = package_dir / "final_qc.json"
    final_qc = read_json(final_qc_path) if final_qc_path.exists() else {}
    if final_qc.get("accepted") and not cleanup.get("accepted"):
        cleanup = {
            **cleanup,
            "executed": True,
            "accepted": True,
            "accepted_via_existing_final_qc": str(final_qc_path),
        }
    selector, raw = _reuse_selector_raw_from_existing_evidence(
        package_dir,
        system=system,
        selector=selector,
        raw=raw,
        topology=topology,
        final_qc=final_qc,
    )
    verify_target("final_qc")
    if bulk3d_mode:
        formal_annealing, post_annealing_qc = (
            run_formal_post_crosslink_bulk3d_annealing(
                package_dir,
                system=system,
                gmx_executable=resolved_gmx,
                ntomp=gromacs_ntomp,
                execute=execute_formal_annealing,
                request_gpu=request_gpu,
            )
        )
    else:
        formal_annealing, post_annealing_qc = run_formal_post_crosslink_annealing(
            package_dir,
            system=system,
            chains=chains,
            gmx_executable=resolved_gmx,
            ntomp=gromacs_ntomp,
            execute=execute_formal_annealing,
            request_gpu=request_gpu,
        )
    annealing_energy_search: dict[str, Any] = {
        "executed": False,
        "accepted": False,
        "required": anneal_until_energy_saturated,
        "reason_not_executed": (
            None
            if anneal_until_energy_saturated
            else "Adaptive annealing energy search was not requested."
        ),
    }
    best_observed_post_qc: dict[str, Any] = {}
    effective_post_qc = post_annealing_qc
    scores_path_override: Path | None = None
    selection_source = "formal_annealing"
    if anneal_until_energy_saturated and bulk3d_mode:
        raise ValueError(
            "Adaptive multi-cycle energy saturation is not yet validated for "
            "periodic 3D bulk; use the formal 11 ns bulk annealing gate."
        )
    if anneal_until_energy_saturated:
        annealing_energy_search, best_observed_post_qc = (
            run_integrated_annealing_energy_search(
                package_dir,
                system=system,
                chains=chains,
                gmx_executable=resolved_gmx,
                request_gpu=request_gpu,
                options=annealing_energy_search_options,
            )
        )
        effective_post_qc = best_observed_post_qc
        score_value = best_observed_post_qc.get("dry_qc_scores")
        scores_path_override = Path(str(score_value)) if score_value else None
        selection_source = "annealing_energy_search_best_observed_minimum"
    if bulk3d_mode:
        selector_audit_path = _bulk3d_selector_audit_path(package_dir)
        selector_audit = (
            read_json(selector_audit_path) if selector_audit_path.is_file() else {}
        )
        candidate_final_selection = {
            "created_at": utc_timestamp(),
            "phase": "periodic_3d_bulk_final_candidate_selection",
            "accepted": bool(
                selector_audit.get("accepted") and effective_post_qc.get("accepted")
            ),
            "selection_source": "formal_bulk3d_annealing",
            "selector_audit": str(selector_audit_path),
            "spatial_and_topological_uniformity": effective_post_qc.get(
                "bulk3d_uniformity_qc", {}
            ),
        }
        production_dir = package_dir / "make_bulk_crosslinked"
        production_dir.mkdir(parents=True, exist_ok=True)
        final_structure_value = effective_post_qc.get("final_structure")
        final_topology_value = effective_post_qc.get("final_topology")
        final_structure_path = (
            Path(str(final_structure_value)).resolve() if final_structure_value else None
        )
        final_topology_path = (
            Path(str(final_topology_value)).resolve() if final_topology_value else None
        )
        published: list[str] = []
        topology_bundle_publication: dict[str, Any] = {}
        release_validation: dict[str, Any] = {}
        if candidate_final_selection["accepted"]:
            for source_path, name in (
                (final_structure_path, "selected_periodic_3d_crosslinked_bulk.gro"),
                (selector_audit_path, "bulk3d_selector_audit.json"),
                (
                    package_dir
                    / "formal_bulk3d_annealing"
                    / "bulk3d_final_thermodynamics.json",
                    "bulk3d_final_thermodynamics.json",
                ),
                (
                    package_dir
                    / "formal_bulk3d_annealing"
                    / "bulk3d_final_annealing_thermodynamics.xvg",
                    "bulk3d_final_annealing_thermodynamics.xvg",
                ),
                (
                    package_dir
                    / "formal_bulk3d_annealing"
                    / "bulk3d_final_post_em_energy.xvg",
                    "bulk3d_final_post_em_energy.xvg",
                ),
            ):
                if source_path is not None and source_path.is_file():
                    shutil.copy2(source_path, production_dir / name)
                    published.append(str(production_dir / name))
            if final_topology_path is None or not final_topology_path.is_file():
                raise RuntimeError(
                    "accepted_bulk3d_candidate_missing_final_topology_bundle"
                )
            ff_dir = _single_forcefield_dir(package_dir)
            topology_bundle_publication = _materialize_package_topology_bundle(
                final_topology_path,
                production_dir / "topol.top",
                ff_dir,
                audit_path=(
                    production_dir / "topology_bundle_publication_audit.json"
                ),
                stage="bulk3d_selected_output_topology_bundle_publication",
            )
            published.extend(
                str(row["target"])
                for row in topology_bundle_publication.get("copied_files", [])
            )
            candidate_final_selection["topology_bundle_publication"] = (
                topology_bundle_publication
            )
            release_validation = record_membrane_release(
                production_dir / "selected_periodic_3d_crosslinked_bulk.gro",
                package_dir / "formal_bulk3d_annealing" / "formal_em.mdp",
                gmx=resolved_gmx,
                source_structure=final_structure_path,
            )
            published.append(str(production_dir / "release_manifest.json"))
            if release_validation["accepted"]:
                published.append(str(production_dir / RELEASE_MDP))
        dry_stage_complete = {
            "created_at": utc_timestamp(),
            "phase": "periodic_3d_bulk_stage_complete",
            "accepted": bool(candidate_final_selection["accepted"] and release_validation["accepted"]),
            "output_dir": str(production_dir),
            "published_files": published,
            "topology_bundle_publication": topology_bundle_publication,
            "release_validation": release_validation,
        }
        write_json(package_dir / "bulk3d_final_candidate_selection.json", candidate_final_selection)
        write_json(production_dir / "bulk3d_stage_complete.json", dry_stage_complete)
    else:
        candidate_final_selection, dry_stage_complete = run_final_candidate_selection(
            package_dir,
            system=system,
            crosslinks=crosslinks,
            chains=chains,
            min_successful_candidates=min_successful_candidates,
            scores_path_override=scores_path_override,
            post_qc_override=effective_post_qc,
            selection_source=selection_source,
            uniformity_report_only=uniformity_report_only,
            release_gmx=resolved_gmx,
        )
    required_gate_status = {
        "execute_topology_and_missing_specbond_parameter_checks": bool(
            topology.get("success")
        ),
        "execute_first_dry_relaxation_before_selection": bool(
            first_relax.get("accepted")
        ),
        "add_expected_counterions_and_confirm_neutrality": bool(
            counterions.get("passed")
            and abs(float(counterions.get("expected_neutral_charge_e", 1.0))) < 1.0e-4
        ),
        "run_pre_relaxation_qc": bool(pre_qc.get("executed")),
        "run_crosspargen_cleanup_final_qc": bool(final_qc.get("accepted")),
        "run_formal_11ns_post_crosslink_annealing": bool(
            formal_annealing.get("accepted")
        ),
        "run_post_annealing_dry_qc": bool(effective_post_qc.get("accepted")),
        "run_annealing_energy_search_until_saturated": bool(
            bulk3d_mode or not anneal_until_energy_saturated
            or annealing_energy_search.get("accepted")
        ),
        "run_best_observed_minimum_final_qc": bool(
            bulk3d_mode or not anneal_until_energy_saturated
            or best_observed_post_qc.get("accepted")
        ),
        "run_final_candidate_hard_gates_and_pareto_selection": bool(
            candidate_final_selection.get("accepted")
        ),
        "copy_selected_output_to_make_membrane_crosslinked": bool(
            dry_stage_complete.get("accepted")
        ),
    }
    completion = {
        "created_at": utc_timestamp(),
        "phase": (
            "periodic_3d_bulk_integrated_system_completion"
            if bulk3d_mode
            else "dry2d_integrated_system_completion"
        ),
        "geometry_mode": geometry_mode,
        "pbc_dimensions": pbc_dimensions,
        "initial_packing_policy_version": INITIAL_PACKING_POLICY_VERSION,
        "lammps_wall_model_version": (
            DRY2D_LAMMPS_WALL_MODEL_VERSION if not bulk3d_mode else None
        ),
        "gromacs_wall_policy_version": (
            GROMACS_DRY2D_WALL_POLICY_VERSION if not bulk3d_mode else None
        ),
        "system": system,
        "accepted": bool(
            reuse.get("accepted")
            and unlinked.get("accepted")
            and selector.get("accepted_as_selector_plan")
            and raw.get("success")
            and all(required_gate_status.values())
        ),
        "package_dir": str(package_dir),
        "source_package": str(source),
        "target_system": target_payload,
        "target_system_stage_audits": target_stage_audits,
        "runtime_executables": runtime_tools,
        "runtime_resources": runtime_resources,
        "resume_plan": resume_plan,
        "chains": chains,
        "cus_per_chain": cus_per_chain,
        "crosslinks": crosslinks,
        "counterions_required": target.expected_counterions,
        "candidate_index": candidate_index,
        "selector_distance_policy": selector_distance_policy,
        "selector_distance_window_A": list(selector_distance_window_A),
        "uncrosslinked_packing_candidate_index": packing_candidate_index,
        "rtp_forcefield_reuse": reuse,
        "bonded_coverage_gate": bonded_coverage_gate,
        "uncrosslinked_dry_build": unlinked,
        "first_dry_relaxation": first_relax,
        "pre_crosslink_source_cleanup": source_cleanup,
        "candidate_selection": selector,
        "candidate_files": copied_candidate_files,
        "raw_crosslinked_build": raw,
        "topology": topology,
        "counterions": counterions,
        "pre_relaxation_qc": pre_qc,
        "cleanup": cleanup,
        "final_qc": final_qc,
        "formal_annealing": formal_annealing,
        "post_annealing_dry_qc": post_annealing_qc,
        "annealing_energy_search": annealing_energy_search,
        "best_observed_minimum_post_qc": best_observed_post_qc,
        "effective_final_post_annealing_qc": effective_post_qc,
        "candidate_final_selection": candidate_final_selection,
        "dry_stage_complete": dry_stage_complete,
        "remaining_required_gates": [
            name
            for name, passed in required_gate_status.items()
            if not passed
        ],
    }
    completion.update(
        _primary_failure_from_stages(
            topology=topology,
            counterions=counterions,
            cleanup=cleanup,
            formal_annealing=formal_annealing,
            post_annealing_qc=effective_post_qc,
        )
    )
    if release_failure := dry_stage_complete.get("release_validation", {}).get("failure_reason"):
        completion.update(
            primary_failure_phase="final_publication",
            primary_failure_code=release_failure,
            primary_failure_message="Published inputs failed isolated GROMACS preprocessing.",
        )
    completion = _finalize_runtime_resource_audit(
        package_dir, runtime_resources, completion
    )
    write_json(completion_path, completion)
    return completion


def run_candidate_set_selection(
    system_dir: Path,
    *,
    system: str,
    candidate_results: list[dict[str, Any]],
    min_successful_candidates: int,
) -> dict[str, Any]:
    system_dir = system_dir.resolve()
    system_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []
    accepted: list[dict[str, Any]] = []
    for result in candidate_results:
        package_dir = Path(result["package_dir"]).resolve()
        candidate_index = int(result.get("candidate_index", 0))
        selection = result.get("candidate_final_selection", {})
        dry_stage = result.get("dry_stage_complete", {})
        post_qc = result.get("post_annealing_dry_qc", {})
        score_path = package_dir / "candidate_hard_gate_scores.csv"
        score_rows = read_csv_rows(score_path) if score_path.is_file() else []
        best_score = None
        for row in score_rows:
            if str(row.get("accepted", "")).lower() == "true":
                try:
                    score = float(row.get("score", "inf"))
                except Exception:
                    score = float("inf")
                best_score = score if best_score is None else min(best_score, score)
        passed = bool(selection.get("accepted") and dry_stage.get("accepted"))
        row = {
            "system": system,
            "candidate_index": candidate_index,
            "accepted": passed,
            "package_dir": str(package_dir),
            "post_annealing_qc_accepted": bool(post_qc.get("accepted")),
            "candidate_selection_accepted": bool(selection.get("accepted")),
            "dry_stage_complete": bool(dry_stage.get("accepted")),
            "hard_gate_scores_present": score_path.is_file(),
            "score": "" if best_score is None else best_score,
            "selected_candidate": selection.get("selected_candidate"),
            "remaining_required_gates": ";".join(result.get("remaining_required_gates", [])),
        }
        rows.append(row)
        if passed:
            accepted.append(row)
    write_csv_rows(system_dir / "candidate_set_hard_gate_scores.csv", rows)

    selected = None
    if len(accepted) >= min_successful_candidates:
        selected = min(
            accepted,
            key=lambda row: (
                _float_or_inf(row.get("score")),
                int(row.get("candidate_index", 0)),
            ),
        )
    target_dir = system_dir / "make_membrane_crosslinked"
    publication_error = None
    if selected:
        source_dir = (
            Path(str(selected["package_dir"]))
            / "make_membrane_crosslinked"
        )
        try:
            materialize_topology_bundle(
                source_dir / "topol.top", target_dir / "topol.top",
                audit_path=target_dir / "candidate_set_topology_publication_audit.json",
                stage="candidate_set_topology_publication",
            )
            structure_name = "selected_dry_crosslinked_membrane.gro"
            shutil.copy2(source_dir / structure_name, target_dir / structure_name)
            manifest = source_dir / "release_manifest.json"
            if manifest.is_file():
                record = read_json(manifest)
                if (source_dir / RELEASE_MDP).is_file():
                    shutil.copy2(source_dir / RELEASE_MDP, target_dir / RELEASE_MDP)
                if not verify_release_copy(target_dir, record):
                    raise ValueError("candidate_release_manifest_mismatch")
                shutil.copy2(manifest, target_dir / manifest.name)
            for name in ("candidate_scores.tsv", "candidate_hard_gate_scores.csv",
                         "candidate_pareto_selection.json", "dry_stage_complete.json"):
                if (source_dir / name).is_file():
                    shutil.copy2(source_dir / name, target_dir / name)
            shutil.copy2(
                system_dir / "candidate_set_hard_gate_scores.csv",
                target_dir / "candidate_set_hard_gate_scores.csv",
            )
        except (OSError, ValueError, RuntimeError) as exc:
            publication_error = str(exc)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_system_candidate_set_selection",
        "system": system,
        "accepted": bool(selected) and publication_error is None,
        "candidate_count": len(candidate_results),
        "min_successful_candidates": min_successful_candidates,
        "hard_gate_pass_count": len(accepted),
        "selected_candidate_index": selected.get("candidate_index") if selected else None,
        "selected_package_dir": selected.get("package_dir") if selected else None,
        "target_dir": str(target_dir),
        "scores_csv": str(system_dir / "candidate_set_hard_gate_scores.csv"),
        "reason_not_accepted": publication_error
        if selected
        else (
            f"Only {len(accepted)} candidates passed all per-candidate gates; "
            f"need at least {min_successful_candidates}."
        ),
        "primary_candidate_failure": next(
            (
                {
                    "candidate_index": result.get("candidate_index"),
                    "primary_failure_phase": result.get("primary_failure_phase"),
                    "primary_failure_code": result.get("primary_failure_code"),
                    "primary_failure_message": result.get("primary_failure_message"),
                }
                for result in candidate_results
                if result.get("primary_failure_code")
            ),
            None,
        ),
    }
    if publication_error is not None:
        audit["primary_candidate_failure"] = {
            "candidate_index": selected["candidate_index"],
            "primary_failure_phase": "final_publication",
            "primary_failure_code": "candidate_set_publication_failed",
            "primary_failure_message": publication_error,
        }
    write_json(system_dir / "candidate_set_pareto_selection.json", audit)
    write_json(system_dir / "dry_stage_complete.json", audit)
    return audit


def run_generic_candidate_set(
    *,
    source_package: Path,
    target_run_dir: Path,
    system: str,
    chains: int,
    cus_per_chain: int,
    crosslinks: int,
    box_height_nm: float = 12.0,
    box_nm: tuple[float, float, float] | None = None,
    candidate_index: int = 0,
    candidate_count: int = 5,
    execute_topology: bool = False,
    execute_cleanup: bool = False,
    execute_formal_annealing: bool = False,
    anneal_until_energy_saturated: bool = False,
    annealing_energy_search_options: dict[str, Any] | None = None,
    execute_first_relaxation: bool | None = None,
    min_successful_candidates: int = 1,
    uniformity_report_only: bool = False,
    gmx_executable: str | None = None,
    lammps_command: str | None = None,
    lammps_cpu_command: str | None = None,
    mpiexec_command: str | None = None,
    lammps_acceleration: str = "auto",
    lammps_gpu_id: int = 0,
    lammps_gpu_architecture: str | None = None,
    request_gpu: bool = True,
    gromacs_ntomp: int = 8,
    lammps_ranks: int = 8,
    runtime_resource_options: dict[str, Any] | None = None,
    original_cli_tokens: tuple[str, ...] = (),
    selector_distance_policy: str = "window",
    selector_distance_window_A: tuple[float, float] = DEFAULT_SELECTOR_DISTANCE_WINDOW_A,
) -> dict[str, Any]:
    """Run a bounded candidate search for an arbitrary chemistry package.

    All candidates share the accepted uncrosslinked first-dry structure.  The
    search stops as soon as the requested number of candidates passes every
    hard gate, so failed network variants do not force users to restart the
    full workflow manually.
    """
    if candidate_count < 1:
        raise ValueError("candidate_count must be at least 1")
    if min_successful_candidates < 1:
        raise ValueError("min_successful_candidates must be at least 1")
    if min_successful_candidates > candidate_count:
        raise ValueError(
            "min_successful_candidates cannot exceed candidate_count"
        )

    source_package = source_package.resolve()
    target_run_dir = target_run_dir.resolve()
    target_run_dir.mkdir(parents=True, exist_ok=True)
    candidate_results: list[dict[str, Any]] = []
    shared_first_dry_package: Path | None = None
    accepted_count = 0

    for offset in range(candidate_count):
        index = candidate_index + offset
        candidate_run_dir = (
            target_run_dir
            if offset == 0
            else target_run_dir / "candidates" / f"candidate_{index:02d}"
        )
        candidate_package = candidate_run_dir / "package"
        completion_path = candidate_package / "dry2d_completion_audit.json"
        if completion_path.is_file():
            existing = read_json(completion_path)
            target = existing.get("target_system", {})
            stored_box = tuple(
                float(value) for value in target.get("box_lengths_nm", [])
            )
            requested_box = tuple(float(value) for value in (box_nm or ()))
            same_request = bool(
                existing.get("system") == system
                and int(existing.get("candidate_index", -1)) == index
                and int(existing.get("chains", -1)) == chains
                and int(existing.get("cus_per_chain", -1)) == cus_per_chain
                and int(existing.get("crosslinks", -1)) == crosslinks
                and abs(float(target.get("box_height_nm", -1.0)) - box_height_nm)
                < 1.0e-12
                and stored_box == requested_box
                and existing.get("initial_packing_policy_version")
                == INITIAL_PACKING_POLICY_VERSION
                and existing.get("selector_distance_policy", "window")
                == selector_distance_policy
                and _recorded_selector_distance_window(existing) == tuple(selector_distance_window_A)
            )
            terminal = bool(
                existing.get("candidate_final_selection", {}).get("executed")
            )
            existing_report_only = bool(
                existing.get("candidate_final_selection", {}).get(
                    "uniformity_report_only", False
                )
            )
            existing_gate_policy = existing.get("candidate_final_selection", {}).get(
                "uniformity_gate_policy_version"
            )
            strict_gate_policy_stale = bool(
                not uniformity_report_only
                and existing_gate_policy != UNIFORMITY_GATE_POLICY_VERSION
            )
            if (
                same_request
                and terminal
                and (
                    existing_report_only != uniformity_report_only
                    or strict_gate_policy_stale
                )
            ):
                previous_selection = existing.get("candidate_final_selection", {})
                scores_value = previous_selection.get("candidate_scores")
                scores_path = Path(str(scores_value)) if scores_value else None
                effective_qc = existing.get("effective_final_post_annealing_qc") or (
                    existing.get("post_annealing_dry_qc", {})
                )
                refreshed_selection, refreshed_output = run_final_candidate_selection(
                    candidate_package,
                    system=system,
                    crosslinks=crosslinks,
                    chains=chains,
                    min_successful_candidates=1,
                    scores_path_override=scores_path,
                    post_qc_override=effective_qc,
                    selection_source=str(
                        previous_selection.get("selection_source", "resume_reclassification")
                    ),
                    uniformity_report_only=uniformity_report_only,
                )
                nonselection_remaining = [
                    gate
                    for gate in existing.get("remaining_required_gates", [])
                    if gate
                    not in {
                        "run_final_candidate_hard_gates_and_pareto_selection",
                        "copy_selected_output_to_make_membrane_crosslinked",
                    }
                ]
                existing["candidate_final_selection"] = refreshed_selection
                existing["dry_stage_complete"] = refreshed_output
                existing["remaining_required_gates"] = nonselection_remaining
                if not refreshed_selection.get("accepted"):
                    existing["remaining_required_gates"].append(
                        "run_final_candidate_hard_gates_and_pareto_selection"
                    )
                if not refreshed_output.get("accepted"):
                    existing["remaining_required_gates"].append(
                        "copy_selected_output_to_make_membrane_crosslinked"
                    )
                existing["accepted"] = bool(
                    not existing["remaining_required_gates"]
                    and refreshed_selection.get("accepted")
                    and refreshed_output.get("accepted")
                )
                existing["acceptance_policy_reclassified_at"] = utc_timestamp()
                write_json(completion_path, existing)
            if same_request and terminal:
                print(
                    f"CrossParGen: reusing completed candidate {index} from "
                    f"{completion_path}"
                )
                candidate_results.append(existing)
                if (
                    shared_first_dry_package is None
                    and existing.get("first_dry_relaxation", {}).get("accepted")
                ):
                    shared_first_dry_package = candidate_package
                if existing.get("accepted"):
                    accepted_count += 1
                    if accepted_count >= min_successful_candidates:
                        break
                continue
        candidate_execute_first = execute_first_relaxation
        if shared_first_dry_package is not None:
            adopt_shared_first_dry_relaxation(
                shared_first_dry_package,
                candidate_package,
            )
            candidate_execute_first = False

        try:
            result = run_one_system(
                system,
                run_root=target_run_dir.parent,
                chains=chains,
                cus_per_chain=cus_per_chain,
                crosslinks=crosslinks,
                box_height_nm=box_height_nm,
                box_nm=box_nm,
                candidate_index=index,
                execute_topology=execute_topology,
                execute_cleanup=execute_cleanup,
                execute_formal_annealing=execute_formal_annealing,
                anneal_until_energy_saturated=anneal_until_energy_saturated,
                annealing_energy_search_options=annealing_energy_search_options,
                execute_first_relaxation=candidate_execute_first,
                min_successful_candidates=1,
                uniformity_report_only=uniformity_report_only,
                gmx_executable=gmx_executable,
                lammps_command=lammps_command,
                lammps_cpu_command=lammps_cpu_command,
                mpiexec_command=mpiexec_command,
                lammps_acceleration=lammps_acceleration,
                lammps_gpu_id=lammps_gpu_id,
                lammps_gpu_architecture=lammps_gpu_architecture,
                request_gpu=request_gpu,
                gromacs_ntomp=gromacs_ntomp,
                lammps_ranks=lammps_ranks,
                runtime_resource_options=runtime_resource_options,
                package_dir_override=candidate_package,
                source_package=source_package,
                target_run_dir=candidate_run_dir,
                original_cli_tokens=original_cli_tokens,
                selector_distance_policy=selector_distance_policy,
                selector_distance_window_A=selector_distance_window_A,
            )
        except Exception as exc:
            failure = {
                "created_at": utc_timestamp(),
                "phase": "dry2d_candidate_execution_failure",
                "accepted": False,
                "system": system,
                "candidate_index": index,
                "package_dir": str(candidate_package),
                "exception_type": type(exc).__name__,
                "primary_failure_phase": (
                    "balanced_selector" if isinstance(exc, SelectorFailure) else "candidate_execution"
                ),
                "primary_failure_code": (
                    exc.reason if isinstance(exc, SelectorFailure) else "execution_error"
                ),
                "primary_failure_message": str(exc),
                "error": str(exc),
                "remaining_required_gates": ["candidate_execution"],
            }
            candidate_package.mkdir(parents=True, exist_ok=True)
            write_json(candidate_package / "candidate_failure_audit.json", failure)
            result = failure
        candidate_results.append(result)
        if (
            shared_first_dry_package is None
            and result.get("first_dry_relaxation", {}).get("accepted")
        ):
            shared_first_dry_package = candidate_package
        if result.get("accepted"):
            accepted_count += 1
            if accepted_count >= min_successful_candidates:
                break

    selection = run_candidate_set_selection(
        target_run_dir,
        system=system,
        candidate_results=candidate_results,
        min_successful_candidates=min_successful_candidates,
    )
    summary = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_generic_candidate_set",
        "accepted": bool(selection.get("accepted")),
        "system": system,
        "source_package": str(source_package),
        "target_run_dir": str(target_run_dir),
        "candidate_index_start": candidate_index,
        "candidate_count_limit": candidate_count,
        "candidate_count_attempted": len(candidate_results),
        "min_successful_candidates": min_successful_candidates,
        "runtime_resources": runtime_resource_options,
        "stopped_early_after_success": len(candidate_results) < candidate_count,
        "shared_first_dry_package": (
            str(shared_first_dry_package)
            if shared_first_dry_package is not None
            else None
        ),
        "candidate_results": candidate_results,
        "candidate_set_selection": selection,
    }
    write_json(target_run_dir / "dry2d_candidate_set_summary.json", summary)
    return summary


def run_systems(
    systems: list[str],
    *,
    run_root: Path = DEFAULT_RUN_ROOT,
    chains: int = 10,
    cus_per_chain: int = 150,
    crosslinks: int = 120,
    box_height_nm: float = 12.0,
    candidate_index: int = 0,
    candidate_count: int = 1,
    execute_topology: bool = False,
    execute_cleanup: bool = False,
    execute_formal_annealing: bool = False,
    execute_first_relaxation: bool | None = None,
    min_successful_candidates: int = 3,
    gmx_executable: str | None = None,
    lammps_command: str | None = None,
    mpiexec_command: str | None = None,
    lammps_acceleration: str = "auto",
    lammps_gpu_id: int = 0,
    request_gpu: bool = True,
    gromacs_ntomp: int = 8,
    lammps_ranks: int = 8,
) -> dict[str, Any]:
    run_root = run_root.resolve()
    run_root.mkdir(parents=True, exist_ok=True)
    if candidate_count > 1:
        results: list[dict[str, Any]] = []
        rows: list[dict[str, Any]] = []
        system_summaries: list[dict[str, Any]] = []
        for system in systems:
            candidate_results: list[dict[str, Any]] = []
            shared_first_dry_package: Path | None = None
            for offset in range(candidate_count):
                idx = candidate_index + offset
                candidate_package = (
                    run_root
                    / f"system{system}"
                    / "candidates"
                    / f"candidate_{idx:02d}"
                    / "package"
                )
                candidate_execute_first = execute_first_relaxation
                if shared_first_dry_package is not None:
                    adopt_shared_first_dry_relaxation(
                        shared_first_dry_package,
                        candidate_package,
                    )
                    candidate_execute_first = False
                result = run_one_system(
                    system,
                    run_root=run_root,
                    chains=chains,
                    cus_per_chain=cus_per_chain,
                    crosslinks=crosslinks,
                    box_height_nm=box_height_nm,
                    candidate_index=idx,
                    execute_topology=execute_topology,
                    execute_cleanup=execute_cleanup,
                    execute_formal_annealing=execute_formal_annealing,
                    execute_first_relaxation=candidate_execute_first,
                    min_successful_candidates=1,
                    gmx_executable=gmx_executable,
                    lammps_command=lammps_command,
                    mpiexec_command=mpiexec_command,
                    lammps_acceleration=lammps_acceleration,
                    lammps_gpu_id=lammps_gpu_id,
                    request_gpu=request_gpu,
                    gromacs_ntomp=gromacs_ntomp,
                    lammps_ranks=lammps_ranks,
                    package_dir_override=candidate_package,
                )
                if (
                    shared_first_dry_package is None
                    and result["first_dry_relaxation"].get("accepted")
                ):
                    shared_first_dry_package = candidate_package
                candidate_results.append(result)
                results.append(result)
                rows.append(
                    {
                        "system": result["system"],
                        "candidate_index": result["candidate_index"],
                        "accepted": result["accepted"],
                        "package_dir": result["package_dir"],
                        "uncrosslinked_accepted": result["uncrosslinked_dry_build"]["accepted"],
                        "selector_accepted": result["candidate_selection"]["accepted_as_selector_plan"],
                        "raw_build_success": result["raw_crosslinked_build"]["success"],
                        "topology_success": result["topology"].get("success"),
                        "first_relaxation_accepted": result["first_dry_relaxation"].get("accepted"),
                        "counterions_passed": result["counterions"].get("passed"),
                        "pre_qc_executed": result["pre_relaxation_qc"].get("executed"),
                        "pre_qc_accepted": result["pre_relaxation_qc"].get("accepted"),
                        "final_qc_accepted": result["final_qc"].get("accepted"),
                        "formal_annealing_accepted": result.get("formal_annealing", {}).get("accepted"),
                        "post_annealing_qc_accepted": result.get("post_annealing_dry_qc", {}).get("accepted"),
                        "final_candidate_selection_accepted": result.get("candidate_final_selection", {}).get("accepted"),
                        "dry_stage_complete": result.get("dry_stage_complete", {}).get("accepted"),
                        "remaining_required_gates": ";".join(result["remaining_required_gates"]),
                    }
                )
            system_summaries.append(
                run_candidate_set_selection(
                    run_root / f"system{system}",
                    system=system,
                    candidate_results=candidate_results,
                    min_successful_candidates=min_successful_candidates,
                )
            )
        write_csv_rows(run_root / "dry2d_integrated_summary.csv", rows)
        summary = {
            "created_at": utc_timestamp(),
            "phase": "dry2d_integrated_candidate_set_aggregate",
            "accepted": all(item.get("accepted") for item in system_summaries),
            "systems": systems,
            "run_root": str(run_root),
            "candidate_index_start": candidate_index,
            "candidate_count": candidate_count,
            "min_successful_candidates": min_successful_candidates,
            "results": results,
            "system_candidate_selections": system_summaries,
            "summary_csv": str(run_root / "dry2d_integrated_summary.csv"),
        }
        write_json(run_root / "dry2d_integrated_summary.json", summary)
        return summary

    results = [
        run_one_system(
            system,
            run_root=run_root,
            chains=chains,
            cus_per_chain=cus_per_chain,
            crosslinks=crosslinks,
            box_height_nm=box_height_nm,
            candidate_index=candidate_index,
            execute_topology=execute_topology,
            execute_cleanup=execute_cleanup,
            execute_formal_annealing=execute_formal_annealing,
            execute_first_relaxation=execute_first_relaxation,
            min_successful_candidates=min_successful_candidates,
            gmx_executable=gmx_executable,
            lammps_command=lammps_command,
            mpiexec_command=mpiexec_command,
            lammps_acceleration=lammps_acceleration,
            lammps_gpu_id=lammps_gpu_id,
            request_gpu=request_gpu,
            gromacs_ntomp=gromacs_ntomp,
            lammps_ranks=lammps_ranks,
        )
        for system in systems
    ]
    rows = [
        {
            "system": result["system"],
            "accepted": result["accepted"],
            "package_dir": result["package_dir"],
            "uncrosslinked_accepted": result["uncrosslinked_dry_build"]["accepted"],
            "selector_accepted": result["candidate_selection"]["accepted_as_selector_plan"],
            "raw_build_success": result["raw_crosslinked_build"]["success"],
            "topology_success": result["topology"].get("success"),
            "first_relaxation_accepted": result["first_dry_relaxation"].get("accepted"),
            "counterions_passed": result["counterions"].get("passed"),
            "pre_qc_executed": result["pre_relaxation_qc"].get("executed"),
            "pre_qc_accepted": result["pre_relaxation_qc"].get("accepted"),
            "final_qc_accepted": result["final_qc"].get("accepted"),
            "formal_annealing_accepted": result.get("formal_annealing", {}).get(
                "accepted"
            ),
            "post_annealing_qc_accepted": result.get("post_annealing_dry_qc", {}).get(
                "accepted"
            ),
            "final_candidate_selection_accepted": result.get(
                "candidate_final_selection", {}
            ).get("accepted"),
            "dry_stage_complete": result.get("dry_stage_complete", {}).get("accepted"),
            "remaining_required_gates": ";".join(result["remaining_required_gates"]),
        }
        for result in results
    ]
    write_csv_rows(run_root / "dry2d_integrated_summary.csv", rows)
    summary = {
        "created_at": utc_timestamp(),
        "phase": "dry2d_integrated_aggregate",
        "accepted": all(result["accepted"] for result in results),
        "systems": systems,
        "run_root": str(run_root),
        "results": results,
        "summary_csv": str(run_root / "dry2d_integrated_summary.csv"),
    }
    write_json(run_root / "dry2d_integrated_summary.json", summary)
    return summary
