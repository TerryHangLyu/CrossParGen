from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

import crosspargen.v5_balanced_selector as selector_module
from crosspargen.audit import read_json

from crosspargen.crosslink_topology_gate import (
    COUNTERION_CLEARANCE_ATTEMPTS_NM,
    _restore_physical_coordinates,
)
from crosspargen.dry2d_integrated import _topology_total_charge
from crosspargen.pe_aromatic_cleanup import _forcefield_parameter_paths
from crosspargen.reaction_application import (
    _parse_rtp_atom_orders,
    _parse_specbond_endpoints,
)
from crosspargen.v5_balanced_selector import (
    ReactionSiteDefinition,
    V5SelectorConfig,
    _candidate_endpoint_wall_feasible,
    _milp_topology_only_decomposed,
    _refine_topology_uniformity,
    _selection_uniformity_metrics,
    _topology_only_balanced_seed,
    _topology_uniformity_targets,
    build_site_inventory,
    effective_candidate_distance_bounds,
    effective_topology_targets,
)
from crosspargen import pinned_v5_selector


def _gro_line(resid: int, resname: str, atom: str, atomid: int, x: float) -> str:
    return f"{resid:5d}{resname:<5s}{atom:>5s}{atomid:5d}{x:8.3f}{0.0:8.3f}{0.0:8.3f}"


def test_metadata_site_inventory_uses_real_attachment_atoms(tmp_path: Path) -> None:
    gro = tmp_path / "input.gro"
    body = [
        _gro_line(1, "N01", "N2", 1, 0.1),
        _gro_line(2, "N02", "N2", 2, 0.2),
        _gro_line(3, "N01", "N2", 3, 0.3),
        _gro_line(4, "N02", "N2", 4, 0.4),
    ]
    gro.write_text("test\n4\n" + "\n".join(body) + "\n  2.0 2.0 4.0\n")
    sites, order, box = build_site_inventory(
        gro,
        chain_count=2,
        residues_per_chain=2,
        site_definition=ReactionSiteDefinition(
            precursor_residue_names=("N01",),
            product_residue_name="B01",
            attachment_atom_name="N2",
            cu_count_per_cru=2,
            eligible_cu_indices=(0,),
        ),
    )
    assert [site["site_id"] for site in sites] == ["chain0:cu0", "chain1:cu0"]
    assert order == [("0", "1"), ("0", "2"), ("1", "1"), ("1", "2")]
    assert box == [20.0, 20.0, 40.0]


def test_metadata_site_inventory_supports_per_precursor_reaction_names(
    tmp_path: Path,
) -> None:
    gro = tmp_path / "input.gro"
    body = [
        _gro_line(1, "N01", "N12", 1, 0.1),
        _gro_line(2, "N02", "N22", 2, 0.2),
        _gro_line(3, "N01", "N12", 3, 0.3),
        _gro_line(4, "N02", "N22", 4, 0.4),
    ]
    gro.write_text("test\n4\n" + "\n".join(body) + "\n  2.0 2.0 4.0\n")
    sites, _order, _box = build_site_inventory(
        gro,
        chain_count=2,
        residues_per_chain=2,
        site_definition=ReactionSiteDefinition(
            precursor_residue_names=("N01", "N02"),
            product_residue_name="",
            attachment_atom_name="",
            cu_count_per_cru=2,
            eligible_cu_indices=(0, 1),
            attachment_atom_by_precursor=(("N01", "N12"), ("N02", "N22")),
            product_residue_by_precursor=(("N01", "B01"), ("N02", "B02")),
        ),
    )
    assert [site["attachment_atom_name"] for site in sites] == [
        "N12",
        "N22",
        "N12",
        "N22",
    ]
    assert [site["product_residue_name"] for site in sites] == [
        "B01",
        "B02",
        "B01",
        "B02",
    ]


class _UniformityGeometryStub:
    @staticmethod
    def xy_bin_for_pair(_candidate, _box, _bins):
        return 0, 0

    @staticmethod
    def z_bin_for_pair(_candidate, _box, _bins, _frame):
        return 0

    @staticmethod
    def endpoint_z_bins_for_pair(_candidate, _box, _bins, _frame):
        return 0, 0


def _uniformity_sites() -> list[dict[str, object]]:
    return [
        {
            "chain_index": chain,
            "chain_id": str(chain),
            "sequence_index": sequence,
            "sequence_id": str(sequence + 1),
            "cu_index_in_cru": sequence % 2,
        }
        for chain in range(2)
        for sequence in range(20)
    ]


def _legacy_atom(chain: int, sequence: int) -> dict[str, object]:
    return {
        "chain": str(chain),
        "resseq": str(sequence + 1),
        "x": float(sequence),
        "y": float(chain),
        "z": 0.0,
    }


def test_candidate_endpoint_wall_filter_requires_one_shared_feasible_direction() -> None:
    def candidate(z_a: float, z_b: float) -> dict[str, object]:
        atom_a = _legacy_atom(0, 0)
        atom_b = _legacy_atom(1, 0)
        atom_a["z"] = z_a
        atom_b["z"] = z_b
        return {"a": atom_a, "b": atom_b, "dist": 10.0}

    assert _candidate_endpoint_wall_feasible(
        candidate(1.0, 9.0),
        box_z_A=10.0,
        margin_A=1.5,
        attachment_distance_a_A=1.0,
        attachment_distance_b_A=1.0,
    )
    assert not _candidate_endpoint_wall_feasible(
        candidate(1.0, 1.0),
        box_z_A=10.0,
        margin_A=1.5,
        attachment_distance_a_A=1.0,
        attachment_distance_b_A=1.0,
    )
    assert not _candidate_endpoint_wall_feasible(
        candidate(0.0, 5.0),
        box_z_A=10.0,
        margin_A=1.5,
        attachment_distance_a_A=1.0,
        attachment_distance_b_A=1.0,
    )


def test_topology_targets_scale_only_when_chain_count_makes_defaults_impossible() -> None:
    config = V5SelectorConfig(crosslinks=72)
    six_chain = effective_topology_targets(config, chain_count=6)
    assert six_chain["effective_min_partner_degree"] == 5
    assert six_chain["effective_min_pair_coverage"] == 15

    eight_chain = effective_topology_targets(
        V5SelectorConfig(crosslinks=96), chain_count=8
    )
    assert eight_chain["effective_min_partner_degree"] == 7
    assert eight_chain["effective_min_pair_coverage"] == 28

    ten_chain = effective_topology_targets(
        V5SelectorConfig(crosslinks=120), chain_count=10
    )
    assert ten_chain["effective_min_partner_degree"] == 7
    assert ten_chain["effective_min_pair_coverage"] == 40


def test_topology_only_selector_removes_legacy_distance_window() -> None:
    minimum, maximum, enforced = effective_candidate_distance_bounds(
        V5SelectorConfig(
            distance_policy="topology_only_experimental",
            distance_weight=0.0,
            pbc_dimensions="xy",
        ),
        [100.0, 80.0, 150.0],
    )

    assert minimum == 0.0
    assert maximum > 160.0
    assert enforced is False


def test_window_selector_retains_legacy_distance_bounds() -> None:
    minimum, maximum, enforced = effective_candidate_distance_bounds(
        V5SelectorConfig(),
        [100.0, 80.0, 150.0],
    )

    assert (minimum, maximum) == (10.0, 50.0)
    assert enforced is True


@pytest.mark.parametrize("failed_stage", [None, "endpoint_milp", "chain_pair_milp"])
def test_topology_only_decomposed_milp_solves_complete_candidate_graph(
    monkeypatch, failed_stage,
) -> None:
    sites = []
    legacy_atoms = []
    for chain in range(4):
        for offset, sequence in enumerate((1, 3, 5, 7, 9, 11)):
            branch = 1 + offset % 2
            site = {
                "site_id": f"chain{chain}:site{offset}",
                "chain_index": chain,
                "chain_id": str(chain),
                "sequence_index": sequence,
                "sequence_id": str(sequence + 1),
                "cu_index_in_cru": branch,
                "x_A": float(chain * 10 + offset),
                "y_A": float(offset),
                "z_A": 10.0,
            }
            sites.append(site)
            legacy_atoms.append(
                {
                    "chain": str(chain),
                    "resseq": str(sequence + 1),
                    "x": site["x_A"],
                    "y": site["y_A"],
                    "z": site["z_A"],
                }
            )
    candidates = []
    for index, atom_a in enumerate(legacy_atoms):
        for atom_b in legacy_atoms[index + 1 :]:
            if atom_a["chain"] == atom_b["chain"]:
                continue
            distance = abs(float(atom_b["x"]) - float(atom_a["x"]))
            candidates.append(
                {
                    "a": atom_a,
                    "b": atom_b,
                    "dist": distance,
                    "pbc_dimensions": "xy",
                }
            )
    initial = [
        (candidates[index]["a"], candidates[index]["b"], candidates[index]["dist"])
        for index in range(8)
    ]
    site_by_key = {
        (str(site["chain_id"]), str(site["sequence_id"])): site for site in sites
    }
    targets = _topology_uniformity_targets(
        sites,
        chain_count=4,
        endpoints_per_chain=4,
        eligible_branch_indices=(1, 2),
        tolerance=0,
        global_tolerance=0,
    )
    config = V5SelectorConfig(
        crosslinks=8,
        distance_policy="topology_only_experimental",
        distance_weight=0.0,
        min_sequence_separation=2,
        max_unlinked_sequence_run=3,
        sequence_bin_size=6,
        max_sequence_per_chain_bin=3,
        min_pair_coverage=6,
        min_partner_degree=3,
        topology_milp_time_limit_s=10.0,
    )

    if failed_stage:
        from scipy import optimize

        solve = optimize.milp
        calls = 0

        def with_timeout(*args, **kwargs):
            nonlocal calls
            calls += 1
            if calls == (1 if failed_stage == "endpoint_milp" else 2):
                return SimpleNamespace(success=False, status=1, message="Time limit reached", x=None)
            return solve(*args, **kwargs)

        monkeypatch.setattr(optimize, "milp", with_timeout)

    selected, audit = _milp_topology_only_decomposed(
        initial,
        candidates,
        site_by_key=site_by_key,
        targets=targets,
        chain_count=4,
        residues_per_chain=12,
        config=config,
        geometry_module=pinned_v5_selector,
        box_A=[100.0, 100.0, 20.0],
        z_frame=(0.0, 0.0, 20.0, 20.0),
    )

    if failed_stage:
        assert selected is None
        assert audit["accepted"] is False
        assert audit["failure_stage"] == failed_stage
        assert audit["blocker"] == "solver_timeout"
        return
    assert audit["accepted"] is True
    assert audit["complete_crosschain_candidate_graph"] is True
    assert len(selected or []) == 8
    assert audit["pair_coverage"] == 6
    assert audit["minimum_partner_degree"] == 3
    assert audit["final_metrics"]["accepted"] is True


def test_complete_topology_only_graph_skips_local_refinement(monkeypatch) -> None:
    atom_a = {"chain": "0", "resseq": "1"}
    atom_b = {"chain": "1", "resseq": "1"}
    selected = [(atom_a, atom_b, 100.0)]
    initial_metrics = {
        "accepted": False,
        "branch_index_global_violation": 0,
        "score": [1],
    }
    final_metrics = {
        "accepted": True,
        "branch_index_global_violation": 0,
        "score": [0],
    }
    monkeypatch.setattr(
        selector_module,
        "_selection_uniformity_metrics",
        lambda *_args, **_kwargs: initial_metrics,
    )
    decomposed_calls = []

    def fake_decomposed(*_args, **_kwargs):
        decomposed_calls.append(True)
        return list(selected), {
            "accepted": True,
            "final_metrics": final_metrics,
        }

    monkeypatch.setattr(
        selector_module,
        "_milp_topology_only_decomposed",
        fake_decomposed,
    )

    refined, audit = _refine_topology_uniformity(
        selected,
        [{"a": atom_a, "b": atom_b, "dist": 100.0}],
        sites=[],
        site_by_key={},
        targets={"global": {}, "per_chain": {}},
        chain_count=2,
        residues_per_chain=1,
        config=V5SelectorConfig(
            crosslinks=1,
            distance_policy="topology_only_experimental",
            candidate_pool=0,
        ),
        geometry_module=pinned_v5_selector,
        box_A=[100.0, 100.0, 200.0],
        z_frame=(0.0, 0.0, 200.0, 200.0),
    )

    assert refined == selected
    assert decomposed_calls == [True]
    assert audit["direct_milp"] is True
    assert audit["iterations_run"] == 0
    assert audit["switch_to_milp_reason"] == (
        "complete_topology_only_candidate_graph"
    )


def test_topology_only_balanced_seed_avoids_legacy_full_graph_heuristic() -> None:
    atoms = [
        {"chain": str(chain), "resseq": str(sequence), "x": 0.0, "y": 0.0, "z": 0.0}
        for chain in range(4)
        for sequence in range(1, 5)
    ]
    candidates = [
        {"a": atom_a, "b": atom_b, "dist": 1.0}
        for index, atom_a in enumerate(atoms)
        for atom_b in atoms[index + 1 :]
        if atom_a["chain"] != atom_b["chain"]
    ]

    selected = _topology_only_balanced_seed(
        candidates,
        chain_count=4,
        crosslinks=8,
    )

    endpoint_counts = {chain: 0 for chain in range(4)}
    used = set()
    for atom_a, atom_b, _distance in selected:
        used.update(((atom_a["chain"], atom_a["resseq"]), (atom_b["chain"], atom_b["resseq"])))
        endpoint_counts[int(atom_a["chain"])] += 1
        endpoint_counts[int(atom_b["chain"])] += 1
    assert len(selected) == 8
    assert len(used) == 16
    assert set(endpoint_counts.values()) == {4}


def test_topology_uniformity_metrics_cover_branch_quota_and_terminal_runs() -> None:
    sites = _uniformity_sites()
    site_by_key = {(str(row["chain_id"]), str(row["sequence_id"])): row for row in sites}
    targets = _topology_uniformity_targets(
        sites,
        chain_count=2,
        endpoints_per_chain=4,
        eligible_branch_indices=(0, 1),
        tolerance=0,
    )
    selected = [
        (_legacy_atom(0, first), _legacy_atom(1, second), 10.0)
        for first, second in zip((0, 2, 10, 12), (0, 2, 10, 12))
    ]
    metrics = _selection_uniformity_metrics(
        selected,
        site_by_key=site_by_key,
        targets=targets,
        chain_count=2,
        residues_per_chain=20,
        config=V5SelectorConfig(
            crosslinks=4,
            branch_quota_tolerance=0,
            max_unlinked_sequence_run=6,
            xy_bins=1,
            z_bins=1,
        ),
        geometry_module=_UniformityGeometryStub,
        box_A=[20.0, 20.0, 20.0],
        z_frame={},
    )

    assert metrics["accepted"] is False
    assert metrics["branch_index_global_violation"] > 0
    assert metrics["branch_index_per_chain_violation"] > 0
    assert metrics["maximum_unlinked_sequence_run_observed"] == 7
    assert metrics["maximum_unlinked_sequence_run_excess"] > 0


def test_endpoint_swap_refinement_satisfies_new_topology_gates() -> None:
    sites = _uniformity_sites()
    site_by_key = {(str(row["chain_id"]), str(row["sequence_id"])): row for row in sites}
    targets = _topology_uniformity_targets(
        sites,
        chain_count=2,
        endpoints_per_chain=4,
        eligible_branch_indices=(0, 1),
        tolerance=0,
    )
    selected = [
        (_legacy_atom(0, first), _legacy_atom(1, second), 10.0)
        for first, second in zip((0, 2, 10, 12), (0, 2, 10, 12))
    ]
    candidates = [
        {"a": _legacy_atom(0, first), "b": _legacy_atom(1, second), "dist": 10.0}
        for first in range(20)
        for second in range(20)
    ]
    refined, audit = _refine_topology_uniformity(
        selected,
        candidates,
        sites=sites,
        site_by_key=site_by_key,
        targets=targets,
        chain_count=2,
        residues_per_chain=20,
        config=V5SelectorConfig(
            crosslinks=4,
            min_sequence_separation=3,
            sequence_bin_size=10,
            xy_bins=1,
            z_bins=1,
            branch_quota_tolerance=0,
            max_unlinked_sequence_run=6,
            topology_refinement_iterations=20_000,
            topology_refinement_restarts=2,
            seed=17,
        ),
        geometry_module=_UniformityGeometryStub,
        box_A=[20.0, 20.0, 20.0],
        z_frame={},
    )

    assert len(refined) == 4
    assert audit["accepted"] is True
    assert audit["final"]["branch_index_counts"] == {"0": 4, "1": 4}
    assert audit["final"]["maximum_unlinked_sequence_run_observed"] <= 6


def test_binary_milp_fallback_repairs_topology_when_local_search_is_disabled() -> None:
    sites = _uniformity_sites()
    site_by_key = {(str(row["chain_id"]), str(row["sequence_id"])): row for row in sites}
    targets = _topology_uniformity_targets(
        sites,
        chain_count=2,
        endpoints_per_chain=4,
        eligible_branch_indices=(0, 1),
        tolerance=0,
    )
    selected = [
        (_legacy_atom(0, first), _legacy_atom(1, second), 10.0)
        for first, second in zip((0, 2, 10, 12), (0, 2, 10, 12))
    ]
    candidates = [
        {"a": _legacy_atom(0, first), "b": _legacy_atom(1, second), "dist": 10.0}
        for first in range(20)
        for second in range(20)
    ]
    refined, audit = _refine_topology_uniformity(
        selected,
        candidates,
        sites=sites,
        site_by_key=site_by_key,
        targets=targets,
        chain_count=2,
        residues_per_chain=20,
        config=V5SelectorConfig(
            crosslinks=4,
            min_sequence_separation=3,
            sequence_bin_size=10,
            xy_bins=1,
            z_bins=1,
            branch_quota_tolerance=0,
            max_unlinked_sequence_run=6,
            topology_refinement_iterations=0,
            topology_refinement_restarts=1,
            topology_milp_time_limit_s=10.0,
            seed=17,
        ),
        geometry_module=_UniformityGeometryStub,
        box_A=[20.0, 20.0, 20.0],
        z_frame={},
    )

    assert len(refined) == 4
    assert audit["accepted"] is True
    assert audit["milp_attempts"][0]["accepted"] is True
    assert audit["milp_attempts"][0]["preserve_pair_counts"] is True
    assert audit["final"]["branch_index_counts"] == {"0": 4, "1": 4}
    assert audit["final"]["maximum_unlinked_sequence_run_observed"] <= 6


@pytest.mark.parametrize("seed_count", [0, 3])
def test_binary_milp_fills_incomplete_seed_and_rejects_insufficient_edges(
    seed_count: int, monkeypatch: pytest.MonkeyPatch,
) -> None:
    sites = _uniformity_sites()
    site_by_key = {(row["chain_id"], row["sequence_id"]): row for row in sites}
    targets = _topology_uniformity_targets(
        sites, chain_count=2, endpoints_per_chain=4,
        eligible_branch_indices=(0, 1), tolerance=0,
    )
    links = [
        (_legacy_atom(0, sequence), _legacy_atom(1, sequence), 10.0)
        for sequence in (0, 5, 10, 15)
    ]
    candidates = [{"a": a, "b": b, "dist": distance} for a, b, distance in links]
    kwargs = dict(
        sites=sites, site_by_key=site_by_key, targets=targets,
        chain_count=2, residues_per_chain=20,
        config=V5SelectorConfig(
            crosslinks=4, xy_bins=1, z_bins=1, branch_quota_tolerance=0,
            max_unlinked_sequence_run=4,
        ),
        geometry_module=_UniformityGeometryStub, box_A=[20.0, 20.0, 20.0], z_frame={},
    )
    refined, audit = _refine_topology_uniformity(links[:seed_count], candidates, **kwargs)
    assert len(refined) == len(links)
    assert all(link in refined for link in links)
    assert audit["iterations_run"] == 0
    assert audit["initial_link_count"] == seed_count
    (attempt,) = audit["milp_attempts"]
    assert not attempt["preserve_pair_counts"]
    assert attempt["requested_link_count"] == attempt["requested_endpoints_per_chain"] == 4
    assert not attempt["verification_failures"]

    with pytest.raises(selector_module.SelectorFailure) as error:
        _refine_topology_uniformity(links[:seed_count], candidates[:-1], **kwargs)
    assert error.value.reason == "infeasible"

    monkeypatch.setattr(
        "scipy.optimize.milp",
        lambda *_args, **_kwargs: SimpleNamespace(
            success=False, status=1, message="Time limit reached", fun=None, x=None,
        ),
    )
    with pytest.raises(selector_module.SelectorFailure) as error:
        _refine_topology_uniformity(links[:seed_count], candidates, **kwargs)
    assert error.value.reason == "solver_timeout"


@pytest.mark.parametrize(("upper_A", "accepted"), [(50.0, False), (65.0, True)])
def test_selector_replays_a_real_candidate_graph_with_a_custom_window(
    tmp_path: Path, upper_A: float, accepted: bool,
) -> None:
    gro = tmp_path / "source.gro"
    gro.write_text(
        "synthetic\n4\n"
        + "\n".join(
            _gro_line(i, "N01", "N2", i, x)
            for i, x in enumerate((0.1, 0.2, 6.1, 6.2), start=1)
        )
        + "\n  20.0 20.0 10.0\n",
        encoding="ascii",
    )
    out = tmp_path / "out"
    kwargs = dict(
        gro_path=gro,
        output_dir=out,
        v5_path=Path(pinned_v5_selector.__file__),
        chain_count=2,
        residues_per_chain=2,
        site_definition=ReactionSiteDefinition(("N01",), "B01", "N2", 1, (0,)),
        config=V5SelectorConfig(crosslinks=1, max_distance_A=upper_A, min_sequence_separation=2),
    )
    if accepted:
        audit = selector_module.run_selector(**kwargs)
        assert audit["accepted"]
        assert audit["selected_link_count"] == 1
        assert 50.0 < audit["selected_endpoint_distance_A"]["max"] <= 65.0
    else:
        with pytest.raises(selector_module.SelectorFailure) as error:
            selector_module.run_selector(**kwargs)
        assert error.value.reason == "candidate_window_empty"
        assert read_json(out / "selector_audit.json")["failure_reason"] == (
            "candidate_window_empty"
        )


def test_binary_milp_can_relax_fixed_pair_counts_when_that_subspace_is_infeasible() -> None:
    sites = [
        {
            "chain_index": chain,
            "chain_id": str(chain),
            "sequence_index": sequence,
            "sequence_id": str(sequence + 1),
            "cu_index_in_cru": sequence % 2,
        }
        for chain in range(4)
        for sequence in range(10)
    ]
    site_by_key = {(str(row["chain_id"]), str(row["sequence_id"])): row for row in sites}
    targets = _topology_uniformity_targets(
        sites,
        chain_count=4,
        endpoints_per_chain=2,
        eligible_branch_indices=(0, 1),
        tolerance=0,
    )
    selected = [
        (_legacy_atom(0, 0), _legacy_atom(1, 0), 10.0),
        (_legacy_atom(0, 4), _legacy_atom(1, 4), 10.0),
        (_legacy_atom(2, 0), _legacy_atom(3, 0), 10.0),
        (_legacy_atom(2, 4), _legacy_atom(3, 4), 10.0),
    ]
    candidates = [
        {"a": atom_a, "b": atom_b, "dist": distance}
        for atom_a, atom_b, distance in selected
    ] + [
        {"a": _legacy_atom(0, 3), "b": _legacy_atom(2, 3), "dist": 10.0},
        {"a": _legacy_atom(1, 3), "b": _legacy_atom(3, 3), "dist": 10.0},
    ]
    refined, audit = _refine_topology_uniformity(
        selected,
        candidates,
        sites=sites,
        site_by_key=site_by_key,
        targets=targets,
        chain_count=4,
        residues_per_chain=10,
        config=V5SelectorConfig(
            crosslinks=4,
            min_pair_coverage=2,
            min_partner_degree=1,
            min_sequence_separation=3,
            sequence_bin_size=10,
            xy_bins=1,
            z_bins=1,
            branch_quota_tolerance=0,
            max_unlinked_sequence_run=6,
            topology_refinement_iterations=0,
            topology_refinement_restarts=1,
            topology_milp_time_limit_s=10.0,
            seed=17,
        ),
        geometry_module=_UniformityGeometryStub,
        box_A=[20.0, 20.0, 20.0],
        z_frame={},
    )

    assert len(refined) == 4
    assert audit["accepted"] is True
    assert audit["milp_attempts"][0]["accepted"] is False
    assert audit["milp_attempts"][0]["preserve_pair_counts"] is True
    assert audit["milp_attempts"][1]["accepted"] is True
    assert audit["milp_attempts"][1]["preserve_pair_counts"] is False
    assert "chain-pair count maximum" in audit["preserved_invariants"]
    assert "chain-pair counts" not in audit["preserved_invariants"]


def test_stalled_local_refinement_switches_to_milp_without_full_iteration_budget(
    monkeypatch,
) -> None:
    sites = _uniformity_sites()
    site_by_key = {(str(row["chain_id"]), str(row["sequence_id"])): row for row in sites}
    targets = _topology_uniformity_targets(
        sites,
        chain_count=2,
        endpoints_per_chain=4,
        eligible_branch_indices=(0, 1),
        tolerance=0,
    )
    selected = [
        (_legacy_atom(0, first), _legacy_atom(1, second), 10.0)
        for first, second in zip((0, 2, 10, 12), (0, 2, 10, 12))
    ]
    candidates = [
        {"a": atom_a, "b": atom_b, "dist": distance}
        for atom_a, atom_b, distance in selected
    ]
    milp_calls: list[bool] = []

    def fake_milp(
        initial_selected,
        _candidates,
        *,
        preserve_pair_counts,
        **_kwargs,
    ):
        milp_calls.append(bool(preserve_pair_counts))
        return list(initial_selected), {
            "accepted": True,
            "preserve_pair_counts": bool(preserve_pair_counts),
            "final_metrics": {"accepted": True, "score": [0]},
        }

    monkeypatch.setattr(
        selector_module,
        "_milp_refine_topology_uniformity",
        fake_milp,
    )
    refined, audit = _refine_topology_uniformity(
        selected,
        candidates,
        sites=sites,
        site_by_key=site_by_key,
        targets=targets,
        chain_count=2,
        residues_per_chain=20,
        config=V5SelectorConfig(
            crosslinks=4,
            min_sequence_separation=3,
            sequence_bin_size=10,
            xy_bins=1,
            z_bins=1,
            branch_quota_tolerance=0,
            max_unlinked_sequence_run=6,
            topology_refinement_iterations=100_000,
            topology_refinement_restarts=3,
            topology_refinement_stall_iterations=5,
            topology_refinement_progress_interval=1,
            topology_direct_milp_candidate_threshold=10_000,
            seed=17,
        ),
        geometry_module=_UniformityGeometryStub,
        box_A=[20.0, 20.0, 20.0],
        z_frame={},
    )

    assert refined == selected
    assert audit["accepted"] is True
    assert audit["iterations_run"] == 5
    assert audit["local_search_stalled"] is True
    assert audit["switch_to_milp_reason"] == "consecutive_iterations_without_improvement"
    assert milp_calls == [True]
    assert any(row["event"] == "switch_to_milp" for row in audit["progress"])


def test_system361_shape_can_switch_directly_to_verified_milp(monkeypatch) -> None:
    sites = _uniformity_sites()
    site_by_key = {(str(row["chain_id"]), str(row["sequence_id"])): row for row in sites}
    targets = _topology_uniformity_targets(
        sites,
        chain_count=2,
        endpoints_per_chain=4,
        eligible_branch_indices=(0, 1),
        tolerance=0,
    )
    selected = [
        (_legacy_atom(0, first), _legacy_atom(1, second), 10.0)
        for first, second in zip((0, 2, 10, 12), (0, 2, 10, 12))
    ]
    candidates = [
        {"a": _legacy_atom(0, first), "b": _legacy_atom(1, second), "dist": 10.0}
        for first in range(20)
        for second in range(20)
    ]

    def fake_milp(initial_selected, _candidates, **kwargs):
        return list(initial_selected), {
            "accepted": True,
            "preserve_pair_counts": kwargs["preserve_pair_counts"],
            "final_metrics": {"accepted": True, "score": [0]},
        }

    monkeypatch.setattr(
        selector_module,
        "_milp_refine_topology_uniformity",
        fake_milp,
    )
    _refined, audit = _refine_topology_uniformity(
        selected,
        candidates,
        sites=sites,
        site_by_key=site_by_key,
        targets=targets,
        chain_count=2,
        residues_per_chain=20,
        config=V5SelectorConfig(
            crosslinks=4,
            branch_quota_tolerance=0,
            max_unlinked_sequence_run=6,
            xy_bins=1,
            z_bins=1,
            topology_direct_milp_candidate_threshold=400,
            topology_direct_milp_global_violation_threshold=1,
            seed=17,
        ),
        geometry_module=_UniformityGeometryStub,
        box_A=[20.0, 20.0, 20.0],
        z_frame={},
    )

    assert audit["accepted"] is True
    assert audit["direct_milp"] is True
    assert audit["iterations_run"] == 0
    assert audit["switch_to_milp_reason"] == "large_exact_quota_problem"


def test_reaction_metadata_parses_rtp_and_two_specbond_endpoints(tmp_path: Path) -> None:
    rtp = tmp_path / "aminoacids.rtp"
    rtp.write_text(
        "[ B01 ]\n[ atoms ]\nN2 opls_1 0 1\nC1 opls_2 0 1\n"
        "[ XLK ]\n[ atoms ]\nCX1 opls_3 0 1\nCX16 opls_3 0 1\n"
    )
    specbond = tmp_path / "specbond.dat"
    specbond.write_text(
        "2\nB01 N2 2 XLK CX1 3 0.153 B01 XLK\n"
        "B01 N2 2 XLK CX16 3 0.153 B01 XLK\n"
    )
    assert _parse_rtp_atom_orders(rtp)["B01"] == ["N2", "C1"]
    endpoints = _parse_specbond_endpoints(
        specbond,
        branch_residue="B01",
        branch_atom="N2",
        linker_residue="XLK",
    )
    assert {row["linker_atom"] for row in endpoints} == {"CX1", "CX16"}
    assert {row["reference_distance_A"] for row in endpoints} == {1.53}


def test_physical_coordinates_are_restored_after_recognition(tmp_path: Path) -> None:
    pdb = tmp_path / "physical.pdb"
    pdb.write_text(
        "ATOM      1   N2 B01 A   1       1.000   2.000   3.000  1.00  0.00           N\n"
        "ATOM      2  CX1 XLK X   2      49.000   2.000   3.000  1.00  0.00           C\nEND\n"
    )
    gro = tmp_path / "recognition.gro"
    gro.write_text(
        "recognition\n2\n"
        + _gro_line(1, "B01", "N2", 1, 0.1)
        + "\n"
        + _gro_line(2, "XLK", "CX1", 2, -0.1)
        + "\n  5.0 5.0 10.0\n"
    )
    output = tmp_path / "physical.gro"
    audit = _restore_physical_coordinates(
        physical_pdb=pdb,
        topology_order_gro=gro,
        output_gro=output,
    )
    lines = output.read_text().splitlines()
    assert audit["success"]
    assert float(lines[2][20:28]) == 0.1
    assert float(lines[3][20:28]) == 4.9


def test_counterion_clearance_is_not_a_hard_steric_gate() -> None:
    assert COUNTERION_CLEARANCE_ATTEMPTS_NM[:2] == (0.35, 0.30)
    assert COUNTERION_CLEARANCE_ATTEMPTS_NM[-1] <= 0.001
    assert COUNTERION_CLEARANCE_ATTEMPTS_NM[-1] > 0.0


def test_topology_charge_uses_exact_decimal_accumulation(tmp_path: Path) -> None:
    topology = tmp_path / "topol.top"
    atom_rows = "\n".join(
        f"{index:5d} opls_x 1 RES A{index} 1 0.1 1.0"
        for index in range(1, 11)
    )
    topology.write_text(f"[ atoms ]\n{atom_rows}\n", encoding="utf-8")
    assert _topology_total_charge(topology) == 1.0


def test_qc_resolves_forcefield_parameters_from_topology_include(tmp_path: Path) -> None:
    forcefield = tmp_path / "generated.ff"
    forcefield.mkdir()
    (forcefield / "forcefield.itp").write_text("; root\n", encoding="utf-8")
    (forcefield / "ffnonbonded.itp").write_text("[ atomtypes ]\n", encoding="utf-8")
    (forcefield / "ffbonded.itp").write_text("[ bondtypes ]\n", encoding="utf-8")
    topology = tmp_path / "topol.top"
    topology.write_text(
        f'#include "{forcefield / "forcefield.itp"}"\n',
        encoding="utf-8",
    )

    assert _forcefield_parameter_paths(tmp_path) == (
        forcefield / "ffnonbonded.itp",
        forcefield / "ffbonded.itp",
    )
