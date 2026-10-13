from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

from .audit import read_json, utc_timestamp, write_json


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _load(package_dir: Path, relative_path: str) -> tuple[Path, dict[str, Any]]:
    path = package_dir / relative_path
    if not path.exists():
        return path, {}
    return path, read_json(path)


def _check(
    checks: list[dict[str, Any]],
    name: str,
    passed: bool,
    evidence: Path,
    **detail: Any,
) -> None:
    checks.append(
        {
            "name": name,
            "passed": bool(passed),
            "evidence": str(evidence.resolve()),
            "detail": detail,
        }
    )


def write_chemistry_stage_gate(
    package_dir: Path,
    topology_audit_path: Path,
    *,
    expected_chains: int | None = None,
    expected_cus_per_chain: int | None = None,
    expected_crosslinks: int | None = None,
    out_path: Path | None = None,
) -> dict[str, Any]:
    """Aggregate post-hoc chemistry and topology evidence before formal building."""
    package_dir = package_dir.resolve()
    topology_audit_path = topology_audit_path.resolve()
    checks: list[dict[str, Any]] = []

    target_path, target = _load(package_dir, "target_system.json")
    chemical_path, chemical = _load(package_dir, "chemical_input_audit.json")
    resp_path, resp = _load(package_dir, "cu_state_resp_fit_audit.json")
    typing_path, typing = _load(package_dir, "cu_state_projected_atom_types_audit.json")
    mapping_path, mapping = _load(package_dir, "foyer_gromacs_type_mapping_audit.json")
    improper_path, improper = _load(
        package_dir, "cu_state_forcefield/cu_state_improper_generation_audit.json"
    )
    forcefield_path, forcefield = _load(
        package_dir, "generated_forcefield/cu_state_gromacs_forcefield_package_audit.json"
    )
    parameter_spec_path, parameter_spec = _load(
        package_dir, "generated_forcefield/effective_central_bond_parameters.json"
    )
    topology = read_json(topology_audit_path) if topology_audit_path.exists() else {}

    expected_scale = {
        "chains": expected_chains,
        "cus_per_chain": expected_cus_per_chain,
        "crosslinks": expected_crosslinks,
    }
    scale_matches = {
        key: expected is None or target.get(key) == expected
        for key, expected in expected_scale.items()
    }
    _check(
        checks,
        "target_system_and_scale",
        bool(target) and all(scale_matches.values()),
        target_path,
        actual={key: target.get(key) for key in expected_scale},
        expected=expected_scale,
        field_matches=scale_matches,
        target_fingerprint=target.get("target_fingerprint"),
    )
    _check(checks, "chemical_input", chemical.get("accepted") is True, chemical_path)

    resp_models = resp.get("models", [])
    frequency_requested = resp.get("frequency_requested", True) is not False
    requested_resp_models = bool(resp_models) and all(
        model.get("success") is True
        and (
            (
                frequency_requested
                and model.get("validation_mode") == "strict_opt_freq_resp"
                and model.get("run", {})
                .get("frequency_summary", {})
                .get("accepted")
                is True
                and not model.get("run", {})
                .get("frequency_summary", {})
                .get("significant_imaginary_frequencies_cm-1", [])
            )
            or (
                not frequency_requested
                and (
                    (
                        model.get("validation_mode")
                        == "optimization_resp_without_frequency"
                        and model.get("run", {}).get("optimization_converged")
                        is True
                        and model.get("run", {}).get("resp_table_present") is True
                    )
                    or (
                        model.get("validation_mode") == "strict_opt_freq_resp"
                        and model.get("run", {})
                        .get("frequency_summary", {})
                        .get("accepted")
                        is True
                    )
                )
            )
        )
        for model in resp_models
    )
    _check(
        checks,
        "strict_orca_resp",
        resp.get("success") is True
        and resp.get("production_ready") is True
        and resp.get("uncovered_projected_atom_count") == 0
        and requested_resp_models,
        resp_path,
        frequency_requested=frequency_requested,
        validation_policy=(
            "strict_opt_freq_resp"
            if frequency_requested
            else "optimization_resp_without_frequency"
        ),
        model_count=len(resp_models),
        model_ids=[model.get("model_id") for model in resp_models],
        maximum_post_constraint_residual_e=resp.get(
            "maximum_post_constraint_residual_e"
        ),
        minimum_frequencies_cm_1={
            model.get("model_id"): model.get("run", {})
            .get("frequency_summary", {})
            .get("minimum_frequency_cm-1")
            for model in resp_models
        },
    )
    _check(
        checks,
        "projected_atom_types",
        typing.get("success") is True
        and typing.get("production_ready") is True
        and typing.get("missing_atom_type_count") == 0,
        typing_path,
        target_state_count=len(typing.get("target_states", [])),
    )
    _check(
        checks,
        "foyer_to_gromacs_mapping",
        mapping.get("accepted") is True,
        mapping_path,
    )
    _check(
        checks,
        "graph_driven_impropers",
        improper.get("accepted") is True and improper.get("unresolved_count") == 0,
        improper_path,
        candidate_count=improper.get("candidate_count"),
        rtp_assignment_count=improper.get("rtp_assignment_count"),
        cross_special_bond_template_count=improper.get(
            "cross_special_bond_template_count"
        ),
    )
    _check(
        checks,
        "gromacs_forcefield_package",
        forcefield.get("success") is True
        and not forcefield.get("missing_atomtype_rows", [])
        and not forcefield.get("missing_atomtypes_atp_rows", []),
        forcefield_path,
        residue_count=forcefield.get("residue_count"),
    )

    source_audits: list[dict[str, Any]] = []
    for key in ("source_angle_audit", "source_fit_audit"):
        source = Path(parameter_spec.get(key, "")) if parameter_spec.get(key) else None
        source_payload = read_json(source) if source and source.exists() else {}
        source_audits.append(
            {
                "kind": key,
                "path": str(source.resolve()) if source else None,
                "exists": bool(source and source.exists()),
                "accepted": source_payload.get("accepted") is True,
                "sha256": _sha256(source) if source and source.exists() else None,
            }
        )
    for model in parameter_spec.get("global_proper_models", []):
        source = Path(model.get("source_fit_audit", "")) if model.get("source_fit_audit") else None
        source_payload = read_json(source) if source and source.exists() else {}
        source_audits.append(
            {
                "kind": "global_proper_model",
                "name": model.get("name"),
                "path": str(source.resolve()) if source else None,
                "exists": bool(source and source.exists()),
                "accepted": source_payload.get("accepted") is True,
                "sha256": _sha256(source) if source and source.exists() else None,
            }
        )
    _check(
        checks,
        "reviewed_missing_parameter_resolution",
        parameter_spec.get("accepted") is True
        and bool(source_audits)
        and all(item["accepted"] for item in source_audits),
        parameter_spec_path,
        provenance=parameter_spec.get("provenance"),
        source_audits=source_audits,
        proper_model_count=len(parameter_spec.get("proper_models", [])),
        global_proper_model_count=len(parameter_spec.get("global_proper_models", [])),
    )

    specbond = topology.get("specbond_check", {})
    effective = topology.get("effective_central_bond_parameter_installation", {})
    topology_passed = (
        topology.get("success") is True
        and topology.get("pdb2gmx_returncode") == 0
        and topology.get("grompp_returncode") == 0
        and topology.get("missing_params") == 0
        and specbond.get("passed") is True
        and specbond.get("missing") == 0
        and topology.get("cross_special_bond_improper_augmentation", {}).get("accepted")
        is True
        and effective.get("accepted") is True
        and effective.get("added_periodic_proper_count", 0) > 0
    )
    _check(
        checks,
        "real_pdb2gmx_specbond_grompp_smoke",
        topology_passed,
        topology_audit_path,
        pdb2gmx_returncode=topology.get("pdb2gmx_returncode"),
        grompp_returncode=topology.get("grompp_returncode"),
        missing_params=topology.get("missing_params"),
        special_bonds_checked=specbond.get("checked"),
        special_bonds_missing=specbond.get("missing"),
        total_charge_e=topology.get("total_charge_e"),
        expected_counterions=topology.get(
            "expected_counterions", topology.get("expected_counterions_cl")
        ),
        counterion_species=topology.get("counterion_species", "CL"),
        added_angle_count=effective.get("added_angle_count"),
        added_periodic_proper_count=effective.get("added_periodic_proper_count"),
    )

    accepted = bool(checks) and all(check["passed"] for check in checks)
    audit = {
        "created_at": utc_timestamp(),
        "phase": "post_hoc_chemistry_forcefield_stage_gate",
        "system": target.get("system_label"),
        "package_dir": str(package_dir),
        "topology_audit": str(topology_audit_path),
        "checks": checks,
        "failed_checks": [check["name"] for check in checks if not check["passed"]],
        "accepted_for_formal_dry2d_build": accepted,
        "policy": (
            "Early RTP/parameter-readiness drafts are retained as historical records. "
            "Formal build readiness follows the explicitly requested RESP validation "
            "level (with or without a harmonic-frequency gate), "
            "reviewed parameter-resolution provenance, and a real pdb2gmx/specbond/grompp gate."
        ),
    }
    destination = out_path.resolve() if out_path else package_dir / "chemistry_stage_gate.json"
    write_json(destination, audit)
    return audit
