from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import crosspargen.membrane_builder as builder
from crosspargen.audit import read_json, write_csv_rows, write_json
from crosspargen.v5_balanced_selector import SelectorFailure


def _selector_inputs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict:
    package = tmp_path / "package"
    package.mkdir()
    source = package / "relaxed.gro"
    source.write_text("source\n", encoding="ascii")
    runtime = package / "pinned_v5_selector.py"
    runtime.write_text("# pinned\n", encoding="ascii")
    monkeypatch.setattr(builder, "_branch_atom_by_residue", lambda _path: {"B0": "N1"})
    monkeypatch.setattr(
        builder,
        "state_to_gromacs_residue",
        lambda state: "B0" if state.endswith("BRANCH") else "N0",
    )
    monkeypatch.setattr(
        builder,
        "_first_dry_relaxed_source",
        lambda _path: (None, None, None, source),
    )
    monkeypatch.setattr(
        builder,
        "_crosslinker_endpoint_contract",
        lambda _path: {
            "A": {"target_distance_A": 1.5},
            "B": {"target_distance_A": 1.5},
        },
    )
    monkeypatch.setattr(builder, "require_selector_runtime", lambda: runtime)
    return {
        "package_dir": package,
        "endpoints": [
            {
                "chain_index": 0,
                "cu_index_in_chain": 0,
                "cru_repeat_index": 0,
                "cu_index_in_cru": 0,
            },
            {
                "chain_index": 1,
                "cu_index_in_chain": 0,
                "cru_repeat_index": 0,
                "cu_index_in_cru": 0,
            },
        ],
        "endpoint_xyz": {
            (0, 0): np.asarray([1.0, 1.0, 10.0]),
            (1, 0): np.asarray([2.0, 2.0, 80.0]),
        },
        "endpoint_box": np.asarray([100.0, 100.0, 200.0]),
        "crosslinks": 1,
        "chains": 2,
        "cus_per_chain": 1,
        "ordered_cu_count": 1,
        "branch_indices": [0],
        "candidate_index": 0,
        "selector_distance_policy": "window",
    }


def _write_accepted_selector_outputs(output_dir: Path) -> None:
    write_csv_rows(
        output_dir / "selected_pairs.csv",
        [
            {
                "link_id": 1,
                "chain_a": 0,
                "chain_b": 1,
                "sequence_index_a": 0,
                "sequence_index_b": 0,
                "cu_index_in_cru_a": 0,
                "cu_index_in_cru_b": 0,
                "precursor_residue_a": "N0",
                "product_residue_a": "B0",
                "attachment_atom_a": "N1",
                "precursor_residue_b": "N0",
                "product_residue_b": "B0",
                "attachment_atom_b": "N1",
            }
        ],
    )
    write_csv_rows(
        output_dir / "xlink_selection_report.csv",
        [
            {
                "z_bin": 2,
                "endpoint_z_bin_a": 0,
                "endpoint_z_bin_b": 4,
                "xy_bin_x": 0,
                "xy_bin_y": 0,
                "center_x_A": 1.5,
                "center_y_A": 1.5,
                "center_z_A": 45.0,
            }
        ],
    )


@pytest.mark.parametrize("reason", ["infeasible", "hard_gate_rejected"])
def test_window_selector_automatically_falls_back_to_topology_only(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, reason: str,
) -> None:
    inputs = _selector_inputs(tmp_path, monkeypatch)
    policies: list[str] = []

    def fake_selector(*, output_dir: Path, config, **_kwargs):
        policies.append(config.distance_policy)
        output_dir.mkdir(parents=True, exist_ok=True)
        if config.distance_policy == "window":
            audit = {"accepted": False, "hard_gate_failures": ["pair_coverage"]}
            write_json(output_dir / "selector_audit.json", audit)
            raise SelectorFailure(reason, "test failure", audit)
        _write_accepted_selector_outputs(output_dir)
        audit = {"accepted": True, "distance_policy": config.distance_policy}
        write_json(output_dir / "selector_audit.json", audit)
        return audit

    monkeypatch.setattr(builder, "run_v5_selector", fake_selector)
    links, audit = builder._select_links_with_pinned_v5(**inputs)

    assert policies == ["window", "topology_only_experimental"]
    assert audit["effective_distance_policy"] == "topology_only_experimental"
    assert audit["selector_resolution"]["automatic_topology_fallback_used"] is True
    assert audit["selector_resolution"]["solver_attempt_count"] == 2
    assert audit["selector_resolution"]["attempts"][0]["failure_reason"] == reason
    assert links[0]["selector_distance_policy"] == "topology_only_experimental"
    assert links[0]["direct_endpoint_distance_A_plan"] > 50.0
    assert (
        inputs["package_dir"]
        / "pinned_v5_selector"
        / "candidate_00"
        / "selector_resolution_audit.json"
    ).is_file()


def test_window_selector_keeps_window_solution_without_fallback(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    inputs = _selector_inputs(tmp_path, monkeypatch)
    policies: list[str] = []

    def fake_selector(*, output_dir: Path, config, **_kwargs):
        policies.append(config.distance_policy)
        output_dir.mkdir(parents=True, exist_ok=True)
        _write_accepted_selector_outputs(output_dir)
        audit = {"accepted": True, "distance_policy": config.distance_policy}
        write_json(output_dir / "selector_audit.json", audit)
        return audit

    monkeypatch.setattr(builder, "run_v5_selector", fake_selector)
    _links, audit = builder._select_links_with_pinned_v5(**inputs)

    assert policies == ["window"]
    assert audit["effective_distance_policy"] == "window"
    assert audit["selector_resolution"]["automatic_topology_fallback_used"] is False
    assert audit["selector_resolution"]["solver_attempt_count"] == 1


@pytest.mark.parametrize(("policy", "reason"), [
    ("strict-window", "infeasible"),
    ("window", "solver_timeout"),
    ("window", "invalid_input"),
])
def test_failure_does_not_expand_window_and_leaves_audit(tmp_path, monkeypatch, policy, reason):
    inputs = _selector_inputs(tmp_path, monkeypatch)
    inputs.update(selector_distance_policy=policy, selector_distance_window_A=(10.0, 65.0))
    calls = []

    def fake_selector(*, config, **_kwargs):
        calls.append((config.distance_policy, config.min_distance_A, config.max_distance_A))
        raise SelectorFailure(reason, "test failure")

    monkeypatch.setattr(builder, "run_v5_selector", fake_selector)
    with pytest.raises(SelectorFailure) as error:
        builder._select_links_with_pinned_v5(**inputs)
    assert error.value.reason == reason
    assert calls == [("window", 10.0, 65.0)]
    audit = read_json(
        inputs["package_dir"] / "pinned_v5_selector/candidate_00/selector_resolution_audit.json"
    )
    assert not audit["accepted"]
    assert audit["failure_reason"] == reason
    assert audit["requested_distance_window_A"] == [10.0, 65.0]
