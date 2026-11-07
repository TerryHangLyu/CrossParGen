from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from crosspargen import membrane_builder
from crosspargen.audit import read_json, write_json
from crosspargen.bulk3d_pair_rules import bulk3d_pair_contract


@pytest.mark.parametrize("crosslinks,cap,quota", [(48, 5, 16), (60, 5, 20), (72, 5, 24), (84, 6, 28)])
def test_six_chain_bulk_pair_defaults(crosslinks: int, cap: int, quota: int) -> None:
    rules = bulk3d_pair_contract(chains=6, crosslinks=crosslinks, eligible_sites_per_chain=90)
    assert rules["effective_pair_cap"] == cap
    assert rules["effective_pair_coverage"] == 15
    assert rules["effective_partner_degree"] == 5
    assert rules["endpoints_per_chain"] == quota


def test_ten_chain_baseline_and_strict_cap() -> None:
    rules = bulk3d_pair_contract(chains=10, crosslinks=120, eligible_sites_per_chain=90)
    assert (rules["effective_pair_cap"], rules["effective_pair_coverage"], rules["effective_partner_degree"]) == (5, 40, 7)
    with pytest.raises(ValueError, match="strict cap 5"):
        bulk3d_pair_contract(chains=6, crosslinks=84, strict_pair_cap=5)


@pytest.mark.parametrize("kwargs", [
    {"chains": 6, "crosslinks": 49},
    {"chains": 6, "crosslinks": 84, "eligible_sites_per_chain": 27},
    {"chains": 2, "crosslinks": 6, "strict_pair_cap": 5},
    {"chains": 6, "crosslinks": 96, "strict_pair_cap": 6},
])
def test_impossible_bulk_pair_contract_fails_before_selection(kwargs: dict[str, int]) -> None:
    with pytest.raises(ValueError, match="bulk3d_pair_config_infeasible"):
        bulk3d_pair_contract(**kwargs)


def _synthetic_bulk_plan(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, dict, Path]:
    package = tmp_path / "package"
    package.mkdir()
    source = package / "source.gro"
    source.write_text("source\n", encoding="ascii")
    write_json(package / "normalized_chemical_input.json", {
        "ordered_CU": [{} for _ in range(10)],
        "branching_indices": list(range(10)),
    })
    positions = {
        (chain, cu): np.array([
            25 + 15 * math.cos(2 * math.pi * chain / 6),
            25 + 15 * math.sin(2 * math.pi * chain / 6),
            25.0,
        ])
        for chain in range(6) for cu in range(28)
    }
    monkeypatch.setattr(membrane_builder, "_first_dry_relaxed_source", lambda _package: ({}, np.zeros(3), [], source))
    monkeypatch.setattr(membrane_builder, "_relaxed_endpoint_xyz_by_key", lambda *_args, **_kwargs: (positions, np.array([100.0, 100.0, 100.0]), str(source)))

    links = []
    next_cu = [0] * 6
    for a in range(6):
        for b in range(a + 1, 6):
            multiplicity = 6 if (a < 3) != (b < 3) else 5
            distance = float(np.linalg.norm(positions[(a, 0)] - positions[(b, 0)]))
            for _ in range(multiplicity):
                cu_a, cu_b = next_cu[a], next_cu[b]
                next_cu[a] += 1
                next_cu[b] += 1
                links.append({
                    "link_id": len(links), "chain_a": a, "chain_b": b,
                    "cu_index_in_chain_a": cu_a, "cu_index_in_chain_b": cu_b,
                    "cu_index_in_cru_a": cu_a % 10, "cu_index_in_cru_b": cu_b % 10,
                    "cru_repeat_a": cu_a // 10, "cru_repeat_b": cu_b // 10,
                    "interchain": True, "endpoint_z_bin_a": 1, "endpoint_z_bin_b": 1,
                    "xy_pbc_endpoint_distance_A_plan": distance,
                    "periodic_endpoint_distance_A_plan": distance,
                    "direct_endpoint_distance_A_plan": distance,
                    "min_endpoint_pair_distance_A": 10.0,
                    "max_endpoint_pair_distance_A": 50.0,
                })
    assert len(links) == 84 and next_cu == [28] * 6
    monkeypatch.setattr(membrane_builder, "_select_links_with_bulk3d", lambda *_args, **_kwargs: (links, {"accepted": True}))
    plan = membrane_builder.write_membrane_plan(
        package, chains=6, cus_per_chain=150, crosslinks=84,
        geometry_mode="periodic_3d_bulk",
    )
    return package, plan, source


def test_outer_plan_accepts_six_chain_84_and_keeps_2d_cap(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    package, plan, _source = _synthetic_bulk_plan(tmp_path, monkeypatch)
    assert plan["accepted_as_selector_plan"] is True
    assert plan["balance"]["chain_pair_max"] == 6
    assert plan["balance"]["chain_pair_max_target"] == 6
    assert plan["balance"]["final_candidate_hard_gate_preview"]["chain_pair_max_le_5"] is False
    assert plan["balance"]["final_candidate_hard_gate_preview"]["chain_pair_max_target_passed"] is True
    assert read_json(package / "membrane_build_audit.json")["accepted_as_selector_plan"] is True
    assert membrane_builder._selector_contract(chains=10, cus_per_chain=150, crosslinks=120, candidate_index=0, geometry_mode="dry_2d_membrane").get("bulk3d_strict_pair_cap") is None


def test_strict_cap_rejects_before_selector(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    package = tmp_path / "package"
    package.mkdir()
    write_json(package / "normalized_chemical_input.json", {"ordered_CU": [{} for _ in range(10)], "branching_indices": list(range(10))})
    monkeypatch.setattr(membrane_builder, "_relaxed_endpoint_xyz_by_key", lambda *_args, **_kwargs: (_ for _ in ()).throw(AssertionError("selector preflight was late")))
    with pytest.raises(ValueError, match="strict cap 5"):
        membrane_builder.write_membrane_plan(package, chains=6, cus_per_chain=150, crosslinks=84, geometry_mode="periodic_3d_bulk", bulk3d_strict_pair_cap=5)


def test_cli_refuses_completed_cache_with_new_strict_cap(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    from crosspargen import cli

    package = tmp_path / "chemistry"
    package.mkdir()
    write_json(package / "normalized_chemical_input.json", {"ordered_CU": [{}], "branching_indices": [0]})
    run_dir = tmp_path / "run"
    (run_dir / "package").mkdir(parents=True)
    write_json(run_dir / "package/bulk3d_completion_audit.json", {"accepted": True})
    write_json(run_dir / "package/membrane_build_audit.json", {"balance": {"chain_pair_max": 5}})
    monkeypatch.setattr(cli, "run_one_dry2d_system", lambda *_args, **_kwargs: (_ for _ in ()).throw(AssertionError("completed run was reused")))
    args = cli.build_parser().parse_args([
        "bulk3d-build", "--package-dir", str(package), "--run-dir", str(run_dir),
        "--chains", "6", "--cus-per-chain", "150", "--crosslinks", "48",
        "--box-nm", "10", "10", "10", "--bulk3d-strict-pair-cap", "4",
        "--gromacs-ntomp", "1", "--lammps-cpu-ranks", "1",
    ])
    assert args.func(args) == 2
    assert read_json(run_dir / "bulk3d_pair_preflight_audit.json")["failure_category"] == "cached_plan_incompatible"


def test_legacy_outer_rejection_is_revalidated_without_rerunning_selector(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    package, plan, _source = _synthetic_bulk_plan(tmp_path, monkeypatch)
    old_hash = dict(plan["plan_provenance"])
    plan["accepted_as_selector_plan"] = False
    plan["plan_provenance"]["selector_implementation_sha256"] = "legacy-implementation"
    write_json(package / "membrane_build_audit.json", plan)
    validation = membrane_builder.validate_membrane_plan(package, plan, chains=6, cus_per_chain=150, crosslinks=84, candidate_index=0, geometry_mode="periodic_3d_bulk")
    assert validation["accepted"], validation
    monkeypatch.setattr(membrane_builder, "write_membrane_plan", lambda *_args, **_kwargs: (_ for _ in ()).throw(AssertionError("selector reran")))
    resolved = membrane_builder.resolve_membrane_plan(package, chains=6, cus_per_chain=150, crosslinks=84, geometry_mode="periodic_3d_bulk")
    assert resolved["accepted_as_selector_plan"] is True
    assert resolved["selector_reused"] is True
    assert resolved["provenance_migration"]["bulk3d_rule_migration"]["accepted"] is True
    assert resolved["legacy_selector_plan_fingerprint"] == membrane_builder._selector_provenance_fingerprint(plan["plan_provenance"])
    assert old_hash["output_sha256"] == resolved["plan_provenance"]["output_sha256"]


@pytest.mark.parametrize("mutation", ["source", "csv", "inner"])
def test_legacy_bulk_plan_rejects_tampering_or_inner_rejection(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, mutation: str) -> None:
    package, plan, source = _synthetic_bulk_plan(tmp_path, monkeypatch)
    plan["accepted_as_selector_plan"] = False
    if mutation == "source":
        source.write_text("tampered\n", encoding="ascii")
    elif mutation == "csv":
        with (package / "crosslink_selection_report.csv").open("a", encoding="ascii") as handle:
            handle.write("tampered\n")
    else:
        plan["balance"]["bulk3d_selector_audit"]["accepted"] = False
    validation = membrane_builder.validate_membrane_plan(package, plan, chains=6, cus_per_chain=150, crosslinks=84, candidate_index=0, geometry_mode="periodic_3d_bulk")
    assert validation["accepted"] is False
    assert validation["failure_category"] in {"inner_selector_rejected", "source_or_output_provenance_mismatch"}
