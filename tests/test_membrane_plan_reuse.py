from __future__ import annotations

from collections import Counter
from pathlib import Path

import pytest

from crosspargen import membrane_builder
from crosspargen.audit import write_json
from crosspargen.dry_membrane_uniformity_qc import effective_strict_uniformity_limits
from crosspargen.selector_runtime import require_selector_runtime


def _write_plan_outputs(package: Path) -> None:
    for name in (
        "crosslink_selection_report.csv",
        "membrane_endpoint_plan.csv",
        "crosslink_balance_summary.csv",
    ):
        (package / name).write_text("header\n", encoding="ascii")
    (package / "crosslink_balance_summary.json").write_text("{}\n", encoding="ascii")


def test_first_dry_selector_source_rebases_old_slurm_path(tmp_path: Path) -> None:
    package = tmp_path / "run" / "package"
    inventory = package / "uncrosslinked_dry_membrane"
    inventory.mkdir(parents=True)
    source = package / "pre_crosslink_source.gro"
    source.write_text("source\n0\n1 1 10\n", encoding="ascii")
    (inventory / "uncrosslinked_residue_inventory.csv").write_text(
        "residue_id,residue_name\n", encoding="ascii"
    )
    write_json(
        package / "first_dry_relaxation_audit.json",
        {
            "accepted": True,
            "selection_structure": (
                "/scratch/private-job/run/package/pre_crosslink_source.gro"
            ),
        },
    )

    resolved = membrane_builder._first_dry_relaxed_source(package)

    assert resolved is not None
    assert resolved[3] == source.resolve()


def _valid_plan(
    package: Path,
    source_gro: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> dict[str, object]:
    _write_plan_outputs(package)
    monkeypatch.setattr(
        membrane_builder,
        "_first_dry_relaxed_source",
        lambda _package: ({}, membrane_builder.np.zeros(3), [], source_gro),
    )
    provenance = membrane_builder._selector_plan_provenance(
        package,
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=0,
        geometry_mode="dry_2d_membrane",
        pinned_v5_audit={
            "v5_reference_sha256": membrane_builder._sha256_file(
                require_selector_runtime()
            )
        },
        bulk3d_audit=None,
    )
    return {
        "accepted_as_selector_plan": True,
        "plan_provenance": provenance,
        "selector_invocation_count": 1,
    }


def test_resolve_reuses_one_validated_selector_plan_without_reinvocation(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    package = tmp_path / "package"
    package.mkdir()
    source_gro = package / "relaxed.gro"
    source_gro.write_text("source\n", encoding="ascii")
    plan = _valid_plan(package, source_gro, monkeypatch)
    write_json(package / "membrane_build_audit.json", plan)

    def forbidden_write(*_args: object, **_kwargs: object) -> dict[str, object]:
        raise AssertionError("selector must not be invoked for a valid cached plan")

    monkeypatch.setattr(membrane_builder, "write_membrane_plan", forbidden_write)
    resolved = membrane_builder.resolve_membrane_plan(package)

    assert resolved["selector_invocation_count"] == 1
    assert resolved["selector_invocations_current_run"] == 0
    assert resolved["selector_lifetime_invocation_count"] == 1
    assert resolved["selector_reused"] is True
    assert resolved["provenance_validation"]["accepted"] is True


def test_resolve_migrates_old_scratch_selector_path_without_reinvocation(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    package = tmp_path / "run" / "package"
    package.mkdir(parents=True)
    source_gro = package / "relaxed.gro"
    source_gro.write_text("source\n", encoding="ascii")
    plan = _valid_plan(package, source_gro, monkeypatch)
    old_source = "/scratch/slurm-job-1/run/package/relaxed.gro"
    plan["plan_provenance"]["source_gro"] = old_source
    legacy_fingerprint = membrane_builder._selector_provenance_fingerprint(
        plan["plan_provenance"]
    )
    write_json(package / "membrane_build_audit.json", plan)

    monkeypatch.setattr(
        membrane_builder,
        "write_membrane_plan",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("portable selector provenance must not rerun selection")
        ),
    )
    resolved = membrane_builder.resolve_membrane_plan(package)

    assert resolved["selector_reused"] is True
    assert resolved["selector_invocations_current_run"] == 0
    assert resolved["plan_provenance"]["source_gro"] == "relaxed.gro"
    assert resolved["legacy_selector_plan_fingerprint"] == legacy_fingerprint
    assert resolved["provenance_migration"] == {
        "applied": True,
        "field": "plan_provenance.source_gro",
        "from": old_source,
        "to": "relaxed.gro",
    }


def test_selector_plan_provenance_mismatch_is_rejected(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    package = tmp_path / "package"
    package.mkdir()
    source_gro = package / "relaxed.gro"
    source_gro.write_text("source\n", encoding="ascii")
    plan = _valid_plan(package, source_gro, monkeypatch)

    validation = membrane_builder.validate_membrane_plan(
        package,
        plan,
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=1,
        geometry_mode="dry_2d_membrane",
    )

    assert validation["accepted"] is False
    assert "selector_config" in validation["failures"]


@pytest.mark.parametrize("overrides", [
    {"selector_distance_policy": "topology_only_experimental"},
    {"selector_distance_window_A": (10.0, 65.0)},
])
def test_selector_distance_change_invalidates_cached_plan(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    overrides: dict,
) -> None:
    package = tmp_path / "package"
    package.mkdir()
    source_gro = package / "relaxed.gro"
    source_gro.write_text("source\n", encoding="ascii")
    plan = _valid_plan(package, source_gro, monkeypatch)

    validation = membrane_builder.validate_membrane_plan(
        package,
        plan,
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=0,
        geometry_mode="dry_2d_membrane",
        **overrides,
    )

    assert validation["accepted"] is False
    assert "selector_config" in validation["failures"]


def test_selector_candidate_graph_change_invalidates_cached_plan(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    package = tmp_path / "package"
    package.mkdir()
    source_gro = package / "relaxed.gro"
    source_gro.write_text("source\n", encoding="ascii")
    plan = _valid_plan(package, source_gro, monkeypatch)
    plan["plan_provenance"]["selector_config"].update(
        {
            "selector_distance_policy": "topology_only_experimental",
            "selector_candidate_pool": 8000,
            "selector_candidate_graph": "bounded_per_chain_pair",
            "selector_distance_weight": 0.0,
        }
    )

    validation = membrane_builder.validate_membrane_plan(
        package,
        plan,
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=0,
        geometry_mode="dry_2d_membrane",
        selector_distance_policy="topology_only_experimental",
    )

    assert validation["accepted"] is False
    assert "selector_config" in validation["failures"]


def test_topology_only_selector_contract_requires_complete_candidate_graph() -> None:
    contract = membrane_builder._selector_contract(
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=0,
        geometry_mode="dry_2d_membrane",
        selector_distance_policy="topology_only_experimental",
    )

    assert contract["selector_candidate_pool"] == 0
    assert contract["selector_candidate_graph"] == "complete_crosschain"
    assert contract["selector_distance_weight"] == 0.0


@pytest.mark.parametrize(("chains", "links", "cap"), [
    (6, 72, 5), (6, 84, 6), (7, 98, 5), (10, 120, 5), (6, 9, 5),
])
def test_balanced_pair_targets_use_same_cap_as_plan_contract_and_qc(chains, links, cap):
    pairs = membrane_builder._balanced_pair_targets(list(range(chains)), links)
    endpoints = Counter(chain for pair in pairs for chain in pair)
    contract = membrane_builder._selector_contract(
        chains=chains, cus_per_chain=150, crosslinks=links, candidate_index=0,
        geometry_mode="dry_2d_membrane",
    )
    qc = effective_strict_uniformity_limits(expected_crosslinks=links, num_chains=chains)
    assert len(pairs) == links
    assert endpoints == {chain: 2 * links // chains for chain in range(chains)}
    assert all(a < b for a, b in pairs)
    assert max(Counter(pairs).values()) <= cap
    assert contract["effective_pair_cap"] == qc["effective_limits"]["chain_pair_max_max"] == cap


def test_all_atom_builder_uses_supplied_plan_without_resolving_again(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    package = tmp_path / "package"
    package.mkdir()
    write_json(package / "normalized_chemical_input.json", {"ordered_CU": ["A"]})
    supplied = {"accepted_as_selector_plan": True, "selector_invocation_count": 1}

    monkeypatch.setattr(
        membrane_builder,
        "resolve_membrane_plan",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("all-atom build must not invoke selector resolution twice")
        ),
    )
    monkeypatch.setattr(
        membrane_builder,
        "validate_membrane_plan",
        lambda *_args, **_kwargs: {"accepted": True, "failures": []},
    )
    monkeypatch.setattr(
        membrane_builder,
        "_rtp_canonical_projected_rows",
        lambda _package: (_ for _ in ()).throw(RuntimeError("past_selector_boundary")),
    )

    with pytest.raises(RuntimeError, match="past_selector_boundary"):
        membrane_builder.build_all_atom_membrane(package, selector_plan=supplied)
