import json
import hashlib
from pathlib import Path

import numpy as np
import pytest

from crosspargen.polyconf_dry_builder import (
    DryBuildConfig,
    _periodic_overlap,
    _periodic_overlap_tree,
    _tree_overlap,
    _model_boundary_side,
    _optimized_model_geometry_path,
    _resolve_state_port_atom_ids,
    _select_generated_forcefield,
    _write_mapped_mature_template,
    load_uncrosslinked_chain_source,
    initial_packing_box_preflight,
    materialize_uncrosslinked_chain_source,
    pack_uncrosslinked_chains,
    _parse_molecule_topology,
    read_rtp_atom_order,
)


def test_generated_forcefield_selection_prefers_successful_backend_audit(
    tmp_path: Path,
) -> None:
    generated = tmp_path / "generated_forcefield"
    foyer = generated / "FOYER.ff"
    strict = generated / "LIGPARGEN_FULL.ff"
    foyer.mkdir(parents=True)
    strict.mkdir()
    (tmp_path / "cu_state_gromacs_forcefield_package_audit.json").write_text(
        json.dumps({"success": True, "forcefield_dir": str(foyer)}),
        encoding="ascii",
    )
    lig_audit = tmp_path / "ligpargen_full/ligpargen_full_audit.json"
    lig_audit.parent.mkdir()
    lig_audit.write_text(
        json.dumps({"success": True, "forcefield_dir": str(strict)}),
        encoding="ascii",
    )

    assert _select_generated_forcefield(tmp_path) == strict.resolve()


def test_optimized_model_geometry_path_uses_qm_backend_audit(tmp_path: Path) -> None:
    model_id = "cu_state_001_resp"
    optimized = tmp_path / "cu_state_qm" / model_id / "gpu4pyscf" / "optimized.xyz"
    optimized.parent.mkdir(parents=True)
    optimized.write_text("1\noptimized\nH 0 0 0\n", encoding="ascii")
    audit = optimized.parent.parent / "model_execution_audit.json"
    audit.write_text(
        json.dumps({"optimized_geometry": str(optimized)}), encoding="utf-8"
    )

    assert _optimized_model_geometry_path(tmp_path, model_id) == optimized.resolve()


def test_optimized_model_geometry_path_supports_legacy_orca_output(tmp_path: Path) -> None:
    model_id = "cu_state_002_resp"
    legacy = tmp_path / "cu_state_resp_models" / f"{model_id}_optfreq.xyz"
    legacy.parent.mkdir(parents=True)
    legacy.write_text("1\noptimized\nH 0 0 0\n", encoding="ascii")

    assert _optimized_model_geometry_path(tmp_path, model_id) == legacy


def test_model_boundary_side_prefers_directional_cap_identity() -> None:
    retained = {"instance_id": "CU0_CU", "residue_index": 1}
    assert _model_boundary_side(
        retained, {"instance_id": "CU0_CU_CAP1", "residue_index": 1}
    ) == "left"
    assert _model_boundary_side(
        retained, {"instance_id": "CU0_CU_CAP2", "residue_index": 1}
    ) == "right"


def test_state_port_resolution_uses_local_names_not_foreign_atom_ids() -> None:
    graph = {
        "nodes": [
            {"atom_id": "START_C1", "local_atom_name": "C1"},
            {"atom_id": "START_C2", "local_atom_name": "C2"},
            {"atom_id": "CAP_C", "local_atom_name": "C1"},
        ]
    }

    assert _resolve_state_port_atom_ids(
        graph,
        {"START_C1", "START_C2"},
        {"left": "C1", "right": "C2"},
    ) == {"left": "START_C1", "right": "START_C2"}


def test_dry_build_sequence_uses_only_terminal_variants(tmp_path: Path) -> None:
    path = tmp_path / "config.json"
    path.write_text(
        json.dumps(
            {
                "system": "probe",
                "cru_residues": ["N00", "N00", "N01", "N02"],
                "starting_residue": "S00",
                "ending_residue": "E02",
                "cu_count_per_chain": 8,
            }
        )
    )
    sequence = DryBuildConfig.from_json(path).residue_sequence()
    assert sequence == ["S00", "N00", "N01", "N02", "N00", "N00", "N01", "E02"]


def test_dry_build_rejects_partial_cru() -> None:
    config = DryBuildConfig(
        system="bad",
        cru_residues=("N00", "N01", "N02"),
        starting_residue="S00",
        ending_residue="E02",
        cu_count_per_chain=10,
    )
    with pytest.raises(ValueError, match="integer multiple"):
        config.residue_sequence()


def test_read_rtp_atom_order(tmp_path: Path) -> None:
    rtp = tmp_path / "probe.rtp"
    rtp.write_text("[ bondedtypes ]\n1 1 3 1\n[ R01 ]\n[ atoms ]\nA CT 0 1\nB HC 0 1\n[ bonds ]\nA B\n")
    assert read_rtp_atom_order(rtp) == {"R01": ["A", "B"]}


def test_parse_molecule_topology_reads_charge_and_bonds(tmp_path: Path) -> None:
    topology = tmp_path / "molecule.itp"
    topology.write_text(
        "[ moleculetype ]\nPOL 3\n"
        "[ atoms ]\n"
        "1 CT 1 N00 C1 1 -0.25 12.011\n"
        "2 CT 2 N01 C2 2  0.25 12.011\n"
        "[ bonds ]\n1 2 1\n",
        encoding="ascii",
    )

    atoms, bonds = _parse_molecule_topology(topology)

    assert atoms[1]["residue_name"] == "N00"
    assert atoms[2]["charge"] == 0.25
    assert bonds == {(1, 2)}


def _write_two_residue_chain(path: Path) -> None:
    path.write_text(
        "ATOM      1  C1  R01 A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      2  C2  R02 A   2       1.530   0.000   0.000  1.00  0.00           C\n"
        "CONECT    1    2\n"
        "CONECT    2    1\n"
        "END\n",
        encoding="ascii",
    )


def test_uncrosslinked_packing_requires_matching_chain_audit(tmp_path: Path) -> None:
    chain = tmp_path / "chain.pdb"
    _write_two_residue_chain(chain)

    with pytest.raises(RuntimeError, match="requires an accepted chain audit"):
        pack_uncrosslinked_chains(
            system="probe", chain_pdb=chain, output_gro=tmp_path / "box.gro",
            chain_count=2, cus_per_chain=2, box_nm=(4.0, 4.0, 4.0),
        )


def test_uncrosslinked_packing_audits_written_gro_coordinates(tmp_path: Path) -> None:
    chain = tmp_path / "chain.pdb"
    _write_two_residue_chain(chain)
    chain.with_suffix(".audit.json").write_text(
        json.dumps({"accepted": True, "atom_count": 2, "residue_count": 2}),
        encoding="utf-8",
    )

    audit = pack_uncrosslinked_chains(
        system="probe",
        chain_pdb=chain,
        output_gro=tmp_path / "box.gro",
        output_pdb=tmp_path / "box.pdb",
        chain_count=3,
        cus_per_chain=2,
        box_nm=(4.0, 4.0, 4.0),
        minimum_interchain_distance_nm=0.25,
        random_seed=11,
    )

    assert audit["accepted"] is True
    assert audit["atom_count"] == 6
    assert audit["residue_count"] == 6
    assert audit["minimum_interchain_distance_nm"] >= 0.25
    assert audit["coordinate_precision_nm"] == 0.001
    assert (tmp_path / "box.gro").read_text().splitlines()[1].strip() == "6"
    pdb = (tmp_path / "box.pdb").read_text(encoding="ascii")
    assert pdb.count("ATOM  ") == 6
    assert pdb.count("TER   ") == 3
    assert " R01 A   1" in pdb
    assert " R01 B   3" in pdb


def test_uncrosslinked_packing_supports_fully_periodic_bulk(tmp_path: Path) -> None:
    chain = tmp_path / "chain.pdb"
    _write_two_residue_chain(chain)
    chain.with_suffix(".audit.json").write_text(
        json.dumps({"accepted": True, "atom_count": 2, "residue_count": 2}),
        encoding="utf-8",
    )

    audit = pack_uncrosslinked_chains(
        system="bulk-probe",
        chain_pdb=chain,
        output_gro=tmp_path / "bulk.gro",
        chain_count=4,
        cus_per_chain=2,
        box_nm=(3.0, 3.0, 3.0),
        minimum_interchain_distance_nm=0.20,
        random_seed=19,
        pbc_dimensions="xyz",
    )

    assert audit["accepted"] is True
    assert audit["pbc_dimensions"] == "xyz"
    assert audit["periodic_overlap_axes"] == ["x", "y", "z"]
    assert audit["direct_boundary_axis"] is None


def test_package_local_chain_source_contract(tmp_path: Path) -> None:
    source = tmp_path / "uncrosslinked_chain_source"
    source.mkdir()
    _write_two_residue_chain(source / "chain.pdb")
    (source / "chain.audit.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "atom_count": 2,
                "residue_count": 2,
                "sequence": ["R01", "R02"],
            }
        ),
        encoding="utf-8",
    )
    (source / "source.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "chain_pdb": "chain.pdb",
                "chain_audit": "chain.audit.json",
            }
        ),
        encoding="utf-8",
    )

    contract = load_uncrosslinked_chain_source(tmp_path)
    assert contract["chain_audit_payload"]["sequence"] == ["R01", "R02"]
    assert Path(contract["chain_pdb_path"]) == (source / "chain.pdb").resolve()


def test_legacy_source_box_is_classified_as_non_inheritable(tmp_path: Path) -> None:
    source = tmp_path / "uncrosslinked_chain_source"
    source.mkdir()
    _write_two_residue_chain(source / "chain.pdb")
    (source / "chain.audit.json").write_text(
        json.dumps({"accepted": True, "atom_count": 2, "residue_count": 2}),
        encoding="utf-8",
    )
    (source / "source.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "chain_pdb": "chain.pdb",
                "chain_audit": "chain.audit.json",
                "box_nm": [15.12, 15.12, 15.12],
            }
        ),
        encoding="utf-8",
    )

    contract = load_uncrosslinked_chain_source(tmp_path)

    assert contract["legacy_box_nm"] == [15.12, 15.12, 15.12]
    assert contract["box_provenance"]["usable_as_build_default"] is False
    assert contract["box_provenance"]["source"] == (
        "legacy_unclassified_build_context"
    )


def test_migrated_source_preserves_legacy_box_only_as_provenance(
    tmp_path: Path,
) -> None:
    source = tmp_path / "uncrosslinked_chain_source"
    source.mkdir()
    _write_two_residue_chain(source / "chain.pdb")
    (source / "chain.audit.json").write_text(
        json.dumps({"accepted": True, "atom_count": 2, "residue_count": 2}),
        encoding="utf-8",
    )
    (source / "source.json").write_text(
        json.dumps(
            {
                "schema": "crosspargen.uncrosslinked_chain_source/v2",
                "accepted": True,
                "chain_pdb": "chain.pdb",
                "chain_audit": "chain.audit.json",
                "box_provenance": {
                    "source": "legacy_unclassified_build_context",
                    "usable_as_build_default": False,
                    "legacy_box_nm": [15.12, 15.12, 15.12],
                },
            }
        ),
        encoding="utf-8",
    )

    contract = load_uncrosslinked_chain_source(tmp_path)

    assert contract["legacy_box_nm"] == [15.12, 15.12, 15.12]
    assert "box_nm" not in contract


def test_packing_preflight_calculates_xy_from_current_build(tmp_path: Path) -> None:
    chain = tmp_path / "chain.pdb"
    _write_two_residue_chain(chain)

    audit = initial_packing_box_preflight(
        chain_pdb=chain,
        chain_count=10,
        box_height_nm=10.0,
        pbc_dimensions="xy",
        z_wall_clearance_nm=0.25,
    )

    assert audit["accepted"] is True
    assert audit["box_nm"][2] == 10.0
    assert audit["box_provenance"]["source"] == "calculated_initial_packing"
    assert audit["box_provenance"]["source_contract_box_used"] is False


def test_packing_preflight_rejects_pathologically_dense_explicit_box(
    tmp_path: Path,
) -> None:
    chain = tmp_path / "chain.pdb"
    _write_two_residue_chain(chain)

    audit = initial_packing_box_preflight(
        chain_pdb=chain,
        chain_count=100,
        box_height_nm=1.0,
        pbc_dimensions="xy",
        z_wall_clearance_nm=0.0,
        requested_box_nm=(1.0, 1.0, 1.0),
    )

    assert audit["accepted"] is False
    assert "excluded-volume load" in audit["failures"][0]


@pytest.mark.parametrize("pbc_dimensions", ["xy", "xyz"])
def test_spatial_index_overlap_matches_reference_minimum_image(
    pbc_dimensions: str,
) -> None:
    rng = np.random.default_rng(1729)
    box = np.array([4.0, 5.0, 6.0])
    existing = rng.random((80, 3)) * box
    candidates = [
        rng.random((20, 3)) * box,
        existing[:20] + np.array([box[0], 0.0, 0.0]),
    ]
    tree = _periodic_overlap_tree(
        existing,
        box,
        pbc_dimensions=pbc_dimensions,
    )

    for candidate in candidates:
        assert _tree_overlap(candidate, tree, 0.25) == _periodic_overlap(
            candidate,
            existing,
            box,
            0.25,
            pbc_dimensions=pbc_dimensions,
        )


def test_packer_rejects_dense_box_before_random_trials(tmp_path: Path) -> None:
    chain = tmp_path / "chain.pdb"
    _write_two_residue_chain(chain)
    chain.with_suffix(".audit.json").write_text(
        json.dumps({"accepted": True, "atom_count": 2, "residue_count": 2}),
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="preflight rejected"):
        pack_uncrosslinked_chains(
            system="dense-probe",
            chain_pdb=chain,
            output_gro=tmp_path / "dense.gro",
            chain_count=100,
            cus_per_chain=2,
            box_nm=(1.0, 1.0, 1.0),
            maximum_trials_per_chain=500_000,
        )

    assert not (tmp_path / "dense.gro").exists()
    assert json.loads(
        (tmp_path / "dense.packing_preflight.json").read_text()
    )["accepted"] is False


def test_materialized_chain_source_is_reusable_across_target_box_heights(
    tmp_path: Path,
) -> None:
    forcefield = tmp_path / "generated_forcefield" / "TEST.ff"
    forcefield.mkdir(parents=True)
    rtp = forcefield / "aminoacids.rtp"
    rtp.write_text("[ R01 ]\n[ atoms ]\nC1 CT 0 1\n", encoding="ascii")
    rtp_hash = hashlib.sha256(rtp.read_bytes()).hexdigest()
    source = tmp_path / "uncrosslinked_chain_source"
    source.mkdir()
    _write_two_residue_chain(source / "chain.pdb")
    (source / "chain.audit.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "atom_count": 2,
                "residue_count": 2,
                "sequence": ["R01", "R02"],
            }
        ),
        encoding="utf-8",
    )
    (source / "source.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "chain_pdb": "chain.pdb",
                "chain_audit": "chain.audit.json",
                "cus_per_chain": 2,
                "active_forcefield": "TEST.ff",
                "active_rtp_sha256": rtp_hash,
                "box_nm": [34.643224, 34.643224, 12.0],
            }
        ),
        encoding="utf-8",
    )

    reused = materialize_uncrosslinked_chain_source(
        tmp_path,
        system="TEST",
        cus_per_chain=2,
        box_nm=(34.643224, 34.643224, 6.0),
    )

    assert reused["box_nm"] == [34.643224, 34.643224, 12.0]
    assert Path(reused["chain_pdb_path"]) == (source / "chain.pdb").resolve()


def test_mature_template_graph_projection_preserves_rtp_order_and_ports(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source.pdb"
    source.write_text(
        "ATOM      1  C1  SRC A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      2  C2  SRC A   1       1.530   0.000   0.000  1.00  0.00           C\n"
        "ATOM      3  H1  SRC A   1       0.000   1.000   0.000  1.00  0.00           H\n"
        "ATOM      4  H2  SRC A   1       1.530   1.000   0.000  1.00  0.00           H\n"
        "ATOM      5  Cx  SRC A   1       3.060   0.000   0.000  1.00  0.00           C\n"
        "ATOM      6  Cy  SRC A   1      -1.530   0.000   0.000  1.00  0.00           C\n"
        "CONECT    1    2    3    6\n"
        "CONECT    2    1    4    5\n"
        "CONECT    3    1\n"
        "CONECT    4    2\n"
        "CONECT    5    2\n"
        "CONECT    6    1\n"
        "END\n",
        encoding="ascii",
    )
    graph = {
        "nodes": [
            {"mol2_name": "A", "atom_id": "left", "local_atom_name": "C1", "element": "C", "project_role": "retained"},
            {"mol2_name": "B", "atom_id": "right", "local_atom_name": "C2", "element": "C", "project_role": "retained"},
            {"mol2_name": "HA", "atom_id": "ha", "local_atom_name": "H1", "element": "H", "project_role": "retained"},
            {"mol2_name": "HB", "atom_id": "hb", "local_atom_name": "H2", "element": "H", "project_role": "retained"},
        ],
        "edges": [
            {"a": "A", "b": "B"},
            {"a": "A", "b": "HA"},
            {"a": "B", "b": "HB"},
        ],
    }
    destination = tmp_path / "R01.pdb"
    audit = _write_mapped_mature_template(
        destination,
        source_template=source,
        residue_name="R01",
        target_state="CU0_NORMAL",
        rtp_atom_order=["RA", "RB", "HRA", "HRB"],
        atom_id_to_rtp_name={
            "left": "RA",
            "right": "RB",
            "ha": "HRA",
            "hb": "HRB",
        },
        graph=graph,
        port_local_atom_names={"left": "C1", "right": "C2"},
        validation="test fixture",
    )
    atom_names = [
        line[12:16].strip()
        for line in destination.read_text(encoding="ascii").splitlines()
        if line.startswith("ATOM  ")
    ]
    assert audit["accepted"] is True
    assert audit["graph_isomorphism_verified"] is True
    assert atom_names == ["C1", "C2", "HRA", "HRB", "Cx", "Cy"]
