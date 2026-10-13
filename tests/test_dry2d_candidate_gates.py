import csv
import json
from pathlib import Path

from crosspargen.dry2d_integrated import (
    INPLANE_RATIO_MAX,
    run_final_candidate_selection,
)


def _write_candidate(
    package_dir: Path,
    inplane_ratio: float,
    *,
    crosslinks: int = 120,
    chain_pair_coverage: int = 40,
    min_partner_degree: int = 7,
) -> None:
    formal_dir = package_dir / "formal_annealing"
    formal_dir.mkdir(parents=True, exist_ok=True)
    (formal_dir / "formal_post_em_xy_wrapped.gro").write_text(
        "selected fixture\n", encoding="ascii"
    )
    (formal_dir / "topol.top").write_text(
        "[ system ]\nselected fixture\n", encoding="ascii"
    )
    forcefield = package_dir / "generated_forcefield" / "TEST.ff"
    forcefield.mkdir(parents=True, exist_ok=True)
    (forcefield / "forcefield.itp").write_text(
        "[ defaults ]\n1 3 yes 0.5 0.5\n", encoding="ascii"
    )
    fields = [
        "label",
        "n_crosslinkers",
        "chain_endpoint_cv",
        "chain_pair_coverage",
        "min_partner_degree",
        "chain_pair_max",
        "xl_xy5_cv",
        "xl_z10_cv",
        "thickness_cv",
        "inplane_ratio",
        "score",
    ]
    row = {
        "label": "candidate00",
        "n_crosslinkers": crosslinks,
        "chain_endpoint_cv": 0,
        "chain_pair_coverage": chain_pair_coverage,
        "min_partner_degree": min_partner_degree,
        "chain_pair_max": 5,
        "xl_xy5_cv": 0.4,
        "xl_z10_cv": 0.4,
        "thickness_cv": 0.035,
        "inplane_ratio": inplane_ratio,
        "score": 1.0,
    }
    with (formal_dir / "post_annealing_candidate_scores.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerow(row)
    (package_dir / "post_annealing_dry_qc.json").write_text(
        json.dumps({"accepted": True}), encoding="utf-8"
    )


def test_inplane_ratio_hard_gate_is_inclusive_at_1_05(tmp_path: Path) -> None:
    assert INPLANE_RATIO_MAX == 1.05
    _write_candidate(tmp_path, INPLANE_RATIO_MAX)
    selection, _complete = run_final_candidate_selection(
        tmp_path,
        system="test",
        crosslinks=120,
        chains=10,
        min_successful_candidates=1,
    )
    assert selection["accepted"] is True
    assert selection["hard_gates"]["inplane_ratio_max"] == 1.05

    _write_candidate(tmp_path, INPLANE_RATIO_MAX + 1.0e-6)
    selection, _complete = run_final_candidate_selection(
        tmp_path,
        system="test",
        crosslinks=120,
        chains=10,
        min_successful_candidates=1,
    )
    assert selection["accepted"] is False


def test_uniformity_report_only_keeps_metrics_without_rejecting_candidate(
    tmp_path: Path,
) -> None:
    _write_candidate(tmp_path, 1.25)
    selection, _complete = run_final_candidate_selection(
        tmp_path,
        system="report-only-test",
        crosslinks=120,
        chains=10,
        min_successful_candidates=1,
        uniformity_report_only=True,
    )

    assert selection["accepted"] is True
    assert selection["uniformity_report_only"] is True
    assert selection["hard_gates"]["enforcement"] == (
        "report_only_except_exact_crosslink_count_and_post_qc"
    )
    with (tmp_path / "candidate_hard_gate_scores.csv").open(
        encoding="utf-8", newline=""
    ) as handle:
        row = next(csv.DictReader(handle))
    assert row["gate_inplane_ratio"] == "False"
    assert row["strict_uniformity_accepted"] == "False"
    assert row["accepted"] == "True"


def test_final_selection_can_package_best_observed_energy_structure(
    tmp_path: Path,
) -> None:
    _write_candidate(tmp_path, 1.04)
    forcefield = tmp_path / "generated_forcefield" / "TEST.ff"
    forcefield.mkdir(parents=True, exist_ok=True)
    (forcefield / "forcefield.itp").write_text(
        "[ defaults ]\n1 3 yes 0.5 0.5\n", encoding="ascii"
    )
    formal_scores = tmp_path / "formal_annealing" / "post_annealing_candidate_scores.tsv"
    adaptive_dir = tmp_path / "annealing_energy_search" / "best_observed_final_qc"
    adaptive_dir.mkdir(parents=True)
    adaptive_scores = adaptive_dir / "best_observed_candidate_scores.tsv"
    formal_scores.replace(adaptive_scores)
    best_structure = adaptive_dir / "best_observed_minimum_xy_wrapped.gro"
    best_topology = adaptive_dir / "topol.top"
    best_structure.write_text("best-observed\n", encoding="utf-8")
    (adaptive_dir / "support.itp").write_text("; support\n", encoding="ascii")
    best_topology.write_text(
        '#include "support.itp"\nbest-topology\n', encoding="utf-8"
    )
    post_qc = {
        "accepted": True,
        "final_structure": str(best_structure),
        "final_topology": str(best_topology),
    }

    selection, complete = run_final_candidate_selection(
        tmp_path,
        system="test",
        crosslinks=120,
        chains=10,
        min_successful_candidates=1,
        scores_path_override=adaptive_scores,
        post_qc_override=post_qc,
        selection_source="annealing_energy_search_best_observed_minimum",
    )

    assert selection["accepted"] is True
    assert selection["selection_source"] == (
        "annealing_energy_search_best_observed_minimum"
    )
    assert complete["accepted"] is True
    target = tmp_path / "make_membrane_crosslinked"
    assert (target / "selected_dry_crosslinked_membrane.gro").read_text(
        encoding="utf-8"
    ) == "best-observed\n"
    assert (target / "topol.top").read_text(encoding="utf-8") == (
        '#include "support.itp"\nbest-topology\n'
    )
    assert (target / "support.itp").is_file()
    assert complete["topology_bundle_publication"]["portable_without_resolver_roots"]


def test_final_uniformity_topology_gates_scale_to_reachable_chain_count(
    tmp_path: Path,
) -> None:
    cases = (
        ("six", 6, 72, 15, 5),
        ("nine", 9, 108, 36, 7),
        ("ten", 10, 120, 40, 7),
    )
    for label, chains, crosslinks, pair_coverage, partner_degree in cases:
        package_dir = tmp_path / label
        _write_candidate(
            package_dir,
            1.0,
            crosslinks=crosslinks,
            chain_pair_coverage=pair_coverage,
            min_partner_degree=partner_degree,
        )
        selection, _complete = run_final_candidate_selection(
            package_dir,
            system=label,
            crosslinks=crosslinks,
            chains=chains,
            min_successful_candidates=1,
        )

        assert selection["accepted"] is True
        targets = selection["hard_gates"]["topology_diversity_targets"]
        assert targets["requested_min_pair_coverage"] == 40
        assert targets["effective_min_pair_coverage"] == pair_coverage
        assert targets["requested_min_partner_degree"] == 7
        assert selection["hard_gates"]["chain_pair_coverage_min"] == float(
            pair_coverage
        )
        assert selection["hard_gates"]["min_partner_degree_min"] == float(
            partner_degree
        )


def test_final_uniformity_does_not_lower_reachable_ten_chain_targets(
    tmp_path: Path,
) -> None:
    _write_candidate(
        tmp_path,
        1.0,
        chain_pair_coverage=39,
        min_partner_degree=7,
    )
    selection, _complete = run_final_candidate_selection(
        tmp_path,
        system="ten-chain-below-target",
        crosslinks=120,
        chains=10,
        min_successful_candidates=1,
    )

    assert selection["accepted"] is False
    assert selection["hard_gates"]["chain_pair_coverage_min"] == 40.0
