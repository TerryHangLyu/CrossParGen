from __future__ import annotations

import json
from pathlib import Path

import pytest

import crosspargen.bulk3d_selector as selector
from crosspargen.bulk3d_selector import (
    Bulk3DSelectorConfig,
    run_bulk3d_selector,
)
from crosspargen.v5_balanced_selector import ReactionSiteDefinition, SelectorFailure


def _write_uniform_sites(path: Path, *, chains: int = 6, residues: int = 16) -> None:
    atoms = []
    atom_id = 1
    box_nm = 10.0
    octants = [
        (2.0 + 5.0 * x, 2.0 + 5.0 * y, 2.0 + 5.0 * z)
        for x in range(2)
        for y in range(2)
        for z in range(2)
    ]
    for chain in range(chains):
        for sequence in range(residues):
            x, y, z = octants[(sequence + chain) % len(octants)]
            jitter = 0.02 * ((3 * chain + sequence) % 7)
            residue_name = "N01" if sequence % 2 == 0 else "N02"
            atoms.append(
                f"{chain * residues + sequence + 1:5d}{residue_name:>5s}{'BR':>5s}"
                f"{atom_id:5d}{(x + jitter):8.3f}{(y + 0.5*jitter):8.3f}"
                f"{(z + 0.25*jitter):8.3f}"
            )
            atom_id += 1
    path.write_text(
        "bulk3d selector test\n"
        + str(len(atoms))
        + "\n"
        + "\n".join(atoms)
        + f"\n{box_nm:10.6f} {box_nm:10.6f} {box_nm:10.6f}\n",
        encoding="ascii",
    )


def test_bulk3d_selector_enforces_topology_and_audits_spatial_balance(
    tmp_path: Path,
) -> None:
    gro = tmp_path / "source.gro"
    _write_uniform_sites(gro)
    audit = run_bulk3d_selector(
        gro_path=gro,
        output_dir=tmp_path / "selector",
        chain_count=6,
        residues_per_chain=16,
        site_definition=ReactionSiteDefinition(
            precursor_residue_names=("N01", "N02"),
            product_residue_name="B01",
            attachment_atom_name="BR",
            cu_count_per_cru=2,
            eligible_cu_indices=(0, 1),
        ),
        config=Bulk3DSelectorConfig(
            crosslinks=12,
            min_distance_A=1.0,
            max_distance_A=90.0,
            preferred_distance_A=45.0,
            max_center_bin_cv=0.35,
            max_endpoint_bin_cv=0.25,
            max_center_bin_span=4,
            max_endpoint_bin_span=6,
            max_candidates_per_chain_pair=200,
            topology_refinement_iterations=0,
            topology_milp_time_limit_s=20.0,
            trials=400,
            seed=17,
        ),
    )

    assert audit["accepted"] is True
    assert audit["pbc_dimensions"] == "xyz"
    assert audit["selected_link_count"] == 12
    assert audit["selected_endpoint_count"] == 24
    assert audit["chain_endpoint_cv"] == 0.0
    assert audit["chain_pair_coverage"] >= 12
    assert audit["min_partner_degree"] >= 4
    assert audit["branch_index_counts"] == {"0": 12, "1": 12}
    assert audit["branch_index_balance_passed"] is True
    assert audit["sequence_spacing_passed"] is True
    assert audit["maximum_unlinked_sequence_run_passed"] is True
    assert audit["selector_spatial_policy"] == "ranking_and_audit_only"
    assert audit["crosslink_center_bin_cv"] >= 0.0
    assert audit["endpoint_bin_cv"] >= 0.0
    assert len((tmp_path / "selector/selected_pairs.csv").read_text().splitlines()) == 13
    saved = json.loads((tmp_path / "selector/selector_audit.json").read_text())
    assert saved["hard_gate_policy"].startswith("A network is emitted only")
    refinement = json.loads(
        (tmp_path / "selector/topology_uniformity_refinement_audit.json").read_text()
    )
    assert refinement["accepted"] is True


@pytest.mark.parametrize(
    ("status", "message", "expected"),
    [(1, "Time limit reached", "solver_timeout"), (2, "Infeasible", "no_solution")],
)
def test_bulk3d_subproblem_failure_does_not_claim_global_infeasibility(
    tmp_path, monkeypatch, status, message, expected,
):
    gro = tmp_path / "source.gro"
    _write_uniform_sites(gro)
    monkeypatch.setattr(selector, "_solve_exact_bulk_network", lambda **_: (
        None, {"failure": "endpoint_selection", "endpoint_selection": {
            "solver_status": status, "solver_message": message,
        }},
    ))
    output = tmp_path / "selector"
    with pytest.raises(SelectorFailure) as error:
        run_bulk3d_selector(
            gro_path=gro, output_dir=output, chain_count=6, residues_per_chain=16,
            site_definition=ReactionSiteDefinition(("N01", "N02"), "B01", "BR", 2, (0, 1)),
            config=Bulk3DSelectorConfig(crosslinks=12, min_distance_A=1.0, max_distance_A=90.0, trials=0),
        )
    assert error.value.reason == expected
    assert json.loads((output / "selector_audit.json").read_text())["failure_reason"] == expected
