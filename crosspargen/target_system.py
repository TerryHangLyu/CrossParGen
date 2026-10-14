from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

from .audit import read_json, utc_timestamp, write_json
from .opls_counterions import (
    boss51_counterion_model,
    counterion_count_for_charge,
    resolve_counterion_species,
)


TARGET_SYSTEM_SCHEMA_VERSION = 4
DEFAULT_BOX_HEIGHT_NM = 12.0


def _stable_hash(payload: dict[str, Any]) -> str:
    encoded = json.dumps(
        payload,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
    ).encode("ascii")
    return hashlib.sha256(encoded).hexdigest()


def chemistry_fingerprint(normalized: dict[str, Any]) -> str:
    ordered_cu = []
    for cu in normalized.get("ordered_CU", []):
        ordered_cu.append(
            {
                "normalized": cu.get("normalized"),
                "net_charge": cu.get("net_charge"),
                "resp_cap": cu.get("resp_cap"),
                "branch_eligible": cu.get("branch_eligible"),
                "port_semantics": cu.get("port_semantics"),
            }
        )
    payload = {
        "ordered_CU": ordered_cu,
        "branching_indices": normalized.get("branching_indices", []),
        "branching_residue": normalized.get("branching_residue", {}),
        "crosslinker": normalized.get("crosslinker", {}),
        "charge_constraints": normalized.get("charge_constraints", {}),
    }
    return _stable_hash(payload)


def infer_system_label(package_dir: Path) -> str:
    audit_path = package_dir / "chemical_input_audit.json"
    if audit_path.is_file():
        audit = read_json(audit_path)
        for key in ("name", "system", "polymer_name"):
            value = audit.get(key)
            if value is not None and str(value).strip():
                return str(value).strip()
    return package_dir.parent.name or package_dir.name


@dataclass(frozen=True)
class TargetSystem:
    system_label: str
    chemistry_fingerprint: str
    chains: int
    cus_per_chain: int
    crosslinks: int
    cu_count_per_cru: int
    crus_per_chain: int
    eligible_cu_indices: tuple[int, ...]
    eligible_sites_per_chain: int
    eligible_sites_total: int
    expected_endpoints_per_chain: int
    crosslinked_product_charge: int
    expected_counterions: int
    counterion_species: str
    counterion_charge_e: float | None
    box_height_nm: float = DEFAULT_BOX_HEIGHT_NM
    geometry_mode: str = "dry_2d_membrane"
    architecture_mode: str = "legacy_single_cru"
    chain_cu_library_indices: tuple[int, ...] = ()
    box_lengths_nm: tuple[float, float, float] = ()

    @property
    def core_payload(self) -> dict[str, Any]:
        payload = {
            "system_label": self.system_label,
            "chemistry_fingerprint": self.chemistry_fingerprint,
            "geometry_mode": self.geometry_mode,
            "chains": self.chains,
            "cus_per_chain": self.cus_per_chain,
            "crosslinks": self.crosslinks,
            "cu_count_per_cru": self.cu_count_per_cru,
            "crus_per_chain": self.crus_per_chain,
            "eligible_cu_indices": list(self.eligible_cu_indices),
            "eligible_sites_per_chain": self.eligible_sites_per_chain,
            "eligible_sites_total": self.eligible_sites_total,
            "expected_endpoints_per_chain": self.expected_endpoints_per_chain,
            "crosslinked_product_charge": self.crosslinked_product_charge,
            "expected_counterions": self.expected_counterions,
            "counterion_species": self.counterion_species,
            "counterion_charge_e": self.counterion_charge_e,
            "box_height_nm": self.box_height_nm,
            "architecture_mode": self.architecture_mode,
            "chain_cu_library_indices": list(self.chain_cu_library_indices),
        }
        if self.box_lengths_nm:
            payload["box_lengths_nm"] = list(self.box_lengths_nm)
        return payload

    @property
    def fingerprint(self) -> str:
        return _stable_hash(self.core_payload)

    @classmethod
    def from_payload(cls, payload: dict[str, Any]) -> "TargetSystem":
        species = str(payload["counterion_species"])
        charge = payload.get("counterion_charge_e")
        if charge is None and species.upper() not in {"NONE", ""}:
            charge = float(boss51_counterion_model(species)["charge"])
        return cls(
            system_label=str(payload["system_label"]),
            chemistry_fingerprint=str(payload["chemistry_fingerprint"]),
            chains=int(payload["chains"]),
            cus_per_chain=int(payload["cus_per_chain"]),
            crosslinks=int(payload["crosslinks"]),
            cu_count_per_cru=int(payload["cu_count_per_cru"]),
            crus_per_chain=int(payload["crus_per_chain"]),
            eligible_cu_indices=tuple(
                int(value) for value in payload["eligible_cu_indices"]
            ),
            eligible_sites_per_chain=int(payload["eligible_sites_per_chain"]),
            eligible_sites_total=int(payload["eligible_sites_total"]),
            expected_endpoints_per_chain=int(
                payload["expected_endpoints_per_chain"]
            ),
            crosslinked_product_charge=int(payload["crosslinked_product_charge"]),
            expected_counterions=int(payload["expected_counterions"]),
            counterion_species=species,
            counterion_charge_e=(float(charge) if charge is not None else None),
            box_height_nm=float(
                payload.get("box_height_nm", DEFAULT_BOX_HEIGHT_NM)
            ),
            geometry_mode=str(payload.get("geometry_mode", "dry_2d_membrane")),
            architecture_mode=str(
                payload.get("architecture_mode", "legacy_single_cru")
            ),
            chain_cu_library_indices=tuple(
                int(value) for value in payload.get("chain_cu_library_indices", [])
            ),
            box_lengths_nm=tuple(
                float(value) for value in payload.get("box_lengths_nm", [])
            ),
        )


def build_target_system(
    package_dir: Path,
    *,
    chains: int,
    cus_per_chain: int,
    crosslinks: int,
    system_label: str | None = None,
    box_height_nm: float = DEFAULT_BOX_HEIGHT_NM,
    geometry_mode: str | None = None,
    box_lengths_nm: Sequence[float] | None = None,
) -> TargetSystem:
    package_dir = package_dir.resolve()
    normalized_path = package_dir / "normalized_chemical_input.json"
    if not normalized_path.is_file():
        raise FileNotFoundError(normalized_path)
    normalized = read_json(normalized_path)
    ordered_cu = normalized.get("ordered_CU", [])
    cu_count_per_cru = len(ordered_cu)
    architecture = normalized.get("architecture") or {}
    architecture_mode = str(architecture.get("mode", "legacy_single_cru"))
    expanded_sequence = architecture.get("expanded_sequence") or []
    explicit_sequence = [
        int(row["cu_library_index"]) for row in expanded_sequence
    ]
    if architecture_mode == "legacy_single_cru":
        # The stored sequence records the parameterization run's requested DP,
        # but legacy --CRU chemistry remains repeatable at build time.
        explicit_sequence = []
    branch_indices = tuple(
        int(value) for value in normalized.get("branching_indices", [])
    )
    charge_constraints = normalized.get("charge_constraints", {})
    product_charge = int(
        charge_constraints.get("crosslinked_product_target_charge") or 0
    )
    requested_counterion_species = str(
        charge_constraints.get("counterion_species")
        or "AUTO"
    )
    counterion_species = resolve_counterion_species(
        product_charge,
        requested_counterion_species,
    )
    resolved_geometry = geometry_mode or (
        "dry_2d_membrane" if branch_indices else "dry_2d_uncrosslinked_membrane"
    )
    valid_geometries = {
        "dry_2d_membrane",
        "dry_2d_uncrosslinked_membrane",
        "periodic_3d_bulk",
        "periodic_3d_uncrosslinked_bulk",
    }
    if resolved_geometry not in valid_geometries:
        errors = [f"unsupported geometry_mode {resolved_geometry!r}"]
    else:
        errors = []
    resolved_box = tuple(float(value) for value in (box_lengths_nm or ()))

    if chains <= 0:
        errors.append("chains must be greater than zero")
    if chains > 62:
        errors.append("chains exceeds the current PDB chain-ID limit of 62")
    if cus_per_chain <= 0:
        errors.append("cus_per_chain must be greater than zero")
    if crosslinks < 0:
        errors.append("crosslinks must be nonnegative")
    if not 0.0 < float(box_height_nm) < 1000.0:
        errors.append("box_height_nm must be greater than 0 and less than 1000")
    if resolved_geometry.startswith("periodic_3d"):
        if len(resolved_box) != 3 or any(
            not 0.0 < length < 1000.0 for length in resolved_box
        ):
            errors.append(
                "periodic 3D bulk requires three --box-nm lengths greater than "
                "0 and less than 1000"
            )
    elif resolved_box:
        if len(resolved_box) != 3 or any(
            not 0.0 < length < 1000.0 for length in resolved_box
        ):
            errors.append(
                "dry 2D explicit box requires three --box-nm lengths greater "
                "than 0 and less than 1000"
            )
        elif abs(resolved_box[2] - float(box_height_nm)) > 1.0e-9:
            errors.append(
                "dry 2D --box-nm Z must equal --box-height-nm"
            )
    if cu_count_per_cru <= 0:
        errors.append("chemistry package has no ordered CUs")
    elif explicit_sequence and cus_per_chain != len(explicit_sequence):
        errors.append(
            f"cus_per_chain {cus_per_chain} conflicts with explicit architecture "
            f"length {len(explicit_sequence)}"
        )
    elif not explicit_sequence and cus_per_chain > 0 and cus_per_chain % cu_count_per_cru:
        errors.append(
            "cus_per_chain must be an integer multiple of the CUs per CRU "
            f"({cu_count_per_cru})"
        )
    if len(set(branch_indices)) != len(branch_indices):
        errors.append("branching indices must be unique")
    invalid_indices = [
        value for value in branch_indices if value < 0 or value >= cu_count_per_cru
    ]
    if invalid_indices:
        errors.append(f"branching indices outside the CRU: {invalid_indices}")
    if crosslinks and not branch_indices:
        errors.append("crosslinks require at least one eligible CU index")
    if product_charge == 0:
        counterion_species = "NONE"

    crus_per_chain = (
        sum(int(row["repeat_count"]) for row in architecture.get("blocks", []))
        if architecture_mode == "ordered_multiblock"
        else cus_per_chain // cu_count_per_cru
        if cu_count_per_cru > 0 and cus_per_chain > 0
        else 0
    )
    eligible_sites_per_chain = (
        sum(library_index in branch_indices for library_index in explicit_sequence)
        if explicit_sequence
        else crus_per_chain * len(branch_indices)
    )
    eligible_sites_total = chains * eligible_sites_per_chain
    endpoint_count = 2 * crosslinks
    if endpoint_count > eligible_sites_total:
        errors.append(
            f"{endpoint_count} requested endpoints exceed "
            f"{eligible_sites_total} eligible sites"
        )
    if chains > 0 and endpoint_count % chains:
        errors.append(
            "2 * crosslinks must be divisible by chains for exact equal "
            "endpoint quotas"
        )
    if errors:
        raise ValueError("Invalid target system: " + "; ".join(errors))

    return TargetSystem(
        system_label=system_label or infer_system_label(package_dir),
        chemistry_fingerprint=chemistry_fingerprint(normalized),
        chains=chains,
        cus_per_chain=cus_per_chain,
        crosslinks=crosslinks,
        cu_count_per_cru=cu_count_per_cru,
        crus_per_chain=crus_per_chain,
        eligible_cu_indices=branch_indices,
        eligible_sites_per_chain=eligible_sites_per_chain,
        eligible_sites_total=eligible_sites_total,
        expected_endpoints_per_chain=endpoint_count // chains,
        crosslinked_product_charge=product_charge,
        expected_counterions=counterion_count_for_charge(
            product_charge,
            crosslinks,
            counterion_species,
        ),
        counterion_species=(
            counterion_species if product_charge else "none"
        ),
        counterion_charge_e=(
            float(boss51_counterion_model(counterion_species)["charge"])
            if product_charge
            else None
        ),
        box_height_nm=float(box_height_nm),
        geometry_mode=resolved_geometry,
        architecture_mode=architecture_mode,
        chain_cu_library_indices=tuple(explicit_sequence),
        box_lengths_nm=resolved_box,
    )


def write_target_system(
    package_dir: Path,
    run_dir: Path,
    target: TargetSystem,
    *,
    source_package: Path,
    original_cli_tokens: Sequence[str] = (),
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    run_dir = run_dir.resolve()
    payload = {
        "schema_version": TARGET_SYSTEM_SCHEMA_VERSION,
        "created_at": utc_timestamp(),
        **target.core_payload,
        "target_fingerprint": target.fingerprint,
        "source_package": str(source_package.resolve()),
        "staged_package": str(package_dir),
        "run_dir": str(run_dir),
        "original_cli_tokens": list(original_cli_tokens),
        "validation": {
            "accepted": True,
            "whole_cru_sequence": True,
            "eligible_site_capacity_ok": 2 * target.crosslinks
            <= target.eligible_sites_total,
            "equal_endpoint_quota_possible": (
                2 * target.crosslinks
            )
            % target.chains
            == 0,
        },
    }
    for path in (package_dir / "target_system.json", run_dir / "target_system.json"):
        if path.is_file():
            existing = read_json(path)
            existing_fingerprint = existing.get("target_fingerprint")
            if int(existing.get("schema_version", 1)) < TARGET_SYSTEM_SCHEMA_VERSION:
                existing_fingerprint = TargetSystem.from_payload(existing).fingerprint
            if existing_fingerprint != target.fingerprint:
                raise ValueError(
                    f"Refusing to replace incompatible target contract: {path}"
                )
        write_json(path, payload)
    return payload


def audit_target_system_stage(
    package_dir: Path,
    *,
    stage: str,
    expected_fingerprint: str,
) -> dict[str, Any]:
    package_dir = package_dir.resolve()
    target_path = package_dir / "target_system.json"
    target_payload = read_json(target_path)
    target = TargetSystem.from_payload(target_payload)
    normalized = read_json(package_dir / "normalized_chemical_input.json")
    current_chemistry_fingerprint = chemistry_fingerprint(normalized)
    safe_stage = re.sub(r"[^A-Za-z0-9_.-]+", "_", stage).strip("_")
    audit = {
        "created_at": utc_timestamp(),
        "phase": "target_system_stage_verification",
        "stage": stage,
        "target_system": str(target_path),
        "target_fingerprint": target.fingerprint,
        "recorded_target_fingerprint": target_payload.get("target_fingerprint"),
        "expected_target_fingerprint": expected_fingerprint,
        "recorded_chemistry_fingerprint": target.chemistry_fingerprint,
        "current_chemistry_fingerprint": current_chemistry_fingerprint,
        "accepted": bool(
            target.fingerprint == target_payload.get("target_fingerprint")
            and target.fingerprint == expected_fingerprint
            and target.chemistry_fingerprint == current_chemistry_fingerprint
        ),
    }
    write_json(
        package_dir / "target_system_stage_audits" / f"{safe_stage}.json",
        audit,
    )
    if not audit["accepted"]:
        raise ValueError(f"Target-system contract failed at stage {stage}")
    return audit
