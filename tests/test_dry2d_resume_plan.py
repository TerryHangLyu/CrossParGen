from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

import pytest

import crosspargen.dry2d_integrated as dry2d
from crosspargen.dry2d_resume import (
    _accepted_post_cleanup_terminal,
    build_dry2d_resume_plan,
    evaluate_completed_first_dry,
    evaluate_first_dry_checkpoint,
    mdp_semantic_sha256,
    topology_semantic_sha256,
)
from crosspargen.dry2d_stage_resume import (
    COUNTERION_INSERTION_POLICY_VERSION,
    gromacs_bond_graph_identity,
    lammps_topology_semantic_sha256,
    stable_sha256,
    write_geometry_checkpoint,
)
from crosspargen.fixed_z_box import (
    DRY2D_LAMMPS_WALL_MODEL_VERSION,
    DRY2D_WALL_CLEARANCE_POLICY_VERSION,
    FIXED_Z_BOX_POLICY_VERSION,
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _three_atom_gro(path: Path, *, shift: float = 0.0) -> None:
    path.write_text(
        "probe\n3\n"
        f"{1:5d}{'POL':<5}{'C1':>5}{1:5d}{0.1 + shift:8.3f}{0.1:8.3f}{5.0:8.3f}\n"
        f"{1:5d}{'POL':<5}{'C2':>5}{2:5d}{0.2 + shift:8.3f}{0.1:8.3f}{5.0:8.3f}\n"
        f"{1:5d}{'POL':<5}{'C3':>5}{3:5d}{0.3 + shift:8.3f}{0.1:8.3f}{5.0:8.3f}\n"
        "3.0 3.0 10.0\n",
        encoding="ascii",
    )


def _three_atom_topology(path: Path) -> None:
    path.write_text(
        "[ moleculetype ]\nPOL 3\n[ atoms ]\n"
        "1 C 1 POL C1 1 0 12\n"
        "2 C 1 POL C2 2 0 12\n"
        "3 C 1 POL C3 3 0 12\n"
        "[ bonds ]\n1 2 1\n2 3 1\n"
        "[ system ]\nprobe\n[ molecules ]\nPOL 1\n",
        encoding="ascii",
    )


def test_accepted_post_cleanup_terminal_supersedes_mutated_counterion_output(
    tmp_path: Path,
) -> None:
    package = tmp_path / "package"
    post_dir = package / "cleanup_profiles" / "post_crosslink_product"
    workdir = post_dir / "workdir"
    workdir.mkdir(parents=True)
    source = workdir / "cleanup_pre_em_box_restored.gro"
    final = package / "crosslinked_full_2d_raw" / "neutral_final.gro"
    final.parent.mkdir()
    topology = workdir / "topol.top"
    final_topology = final.parent / "topol.top"
    _three_atom_gro(source)
    _three_atom_gro(final, shift=0.01)
    _three_atom_topology(topology)
    final_topology.write_bytes(topology.read_bytes())
    topology_semantic = lammps_topology_semantic_sha256(topology)
    topology_graph = gromacs_bond_graph_identity(topology)
    counterion_audit = package / "system091_counterion_insertion_audit.json"
    counterion_audit.write_text(json.dumps({"passed": True}), encoding="utf-8")
    physical_context = {
        "pbc_dimensions": "xy",
        "target_box_height_nm": 10.0,
        "wall_model_version": DRY2D_LAMMPS_WALL_MODEL_VERSION,
        "counterion_count": 0,
        "counterion_source_gro_sha256": "original-counterion-output",
        "topology_lammps_semantic_sha256": topology_semantic,
        "topology_bond_graph_sha256": topology_graph["bond_graph_sha256"],
    }
    checkpoint = write_geometry_checkpoint(
        post_dir / "geometry_repair",
        iteration=0,
        input_gro=source,
        output_gro=source,
        topology=topology,
        qc={"accepted": True},
        accepted=True,
        kind="geometry_repair_round",
        physical_context=physical_context,
        runtime_resources={"lammps_ranks": 12},
        previous_checkpoint_id=None,
    )
    (post_dir / "pre_em_geometry_repair_audit.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "status": "valid",
                "source_gro": str(source),
                "source_gro_sha256": _sha256(source),
                "topology": str(topology),
                "topology_semantic_sha256": topology_semantic,
                "fresh_validation": {"accepted": True},
                "counterion_provenance": {
                    "accepted": True,
                    "audit": str(counterion_audit),
                    "audit_sha256": _sha256(counterion_audit),
                    "counterion_count": 0,
                    "output_gro_sha256": "original-counterion-output",
                    "policy_version": COUNTERION_INSERTION_POLICY_VERSION,
                    "wall_policy_version": DRY2D_WALL_CLEARANCE_POLICY_VERSION,
                },
                "checkpoint": checkpoint,
            }
        ),
        encoding="utf-8",
    )
    (package / "final_qc.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "bond_fail_count": 0,
                "angle_fail_count": 0,
                "piercing_count": 0,
                "network_connectivity_accepted": True,
                "network_component_count": 1,
                "final_structure": str(final),
                "final_topology": str(final_topology),
            }
        ),
        encoding="utf-8",
    )

    accepted = _accepted_post_cleanup_terminal(
        package,
        expected_counterions=0,
        expected_pbc_dimensions="xy",
        target_box_height_nm=10.0,
    )
    assert accepted["accepted"] is True

    final.write_text("mutated\n0\n3 3 10\n", encoding="ascii")
    rejected = _accepted_post_cleanup_terminal(
        package,
        expected_counterions=0,
        expected_pbc_dimensions="xy",
        target_box_height_nm=10.0,
    )
    assert rejected["accepted"] is False
    assert "final_structure_identity" in rejected["failures"]


def test_mdp_semantics_ignore_format_and_comments_but_not_physics(
    tmp_path: Path,
) -> None:
    left = tmp_path / "left.mdp"
    right = tmp_path / "right.mdp"
    changed = tmp_path / "changed.mdp"
    left.write_text(
        "dt = 0.001 ; ps\nnsteps = 11000000\nref-t = 300 1500\n",
        encoding="utf-8",
    )
    right.write_text(
        "; reformatted\nREF-T=3.0e2 1.500e3\nNSTEPS=11000000\nDT=1e-3\n",
        encoding="utf-8",
    )
    changed.write_text(
        "dt = 0.002\nnsteps = 11000000\nref-t = 300 1500\n",
        encoding="utf-8",
    )

    assert mdp_semantic_sha256(left) == mdp_semantic_sha256(right)
    assert mdp_semantic_sha256(left) != mdp_semantic_sha256(changed)


def test_topology_semantics_migrate_legacy_wall_overlay_name(tmp_path: Path) -> None:
    legacy = tmp_path / "legacy"
    current = tmp_path / "current"
    legacy.mkdir()
    current.mkdir()
    wall = "[ atomtypes ]\nW W 0.0 0.0 A 0.3190 0.6500\n"
    (legacy / "xpoly_wall_atomtypes.itp").write_text(wall, encoding="utf-8")
    (current / "crosspargen_wall_atomtypes.itp").write_text(
        "; renamed only\n" + wall, encoding="utf-8"
    )
    (legacy / "topol.top").write_text(
        '#include "xpoly_wall_atomtypes.itp"\n[ system ]\nprobe\n',
        encoding="utf-8",
    )
    (current / "topol.top").write_text(
        '#include "crosspargen_wall_atomtypes.itp"\n[ system ]\nprobe\n',
        encoding="utf-8",
    )

    assert topology_semantic_sha256(legacy / "topol.top") == (
        topology_semantic_sha256(current / "topol.top")
    )


def test_interrupted_checkpoint_accepts_semantic_mdp_and_topology_migration(
    tmp_path: Path,
) -> None:
    package = tmp_path / "package"
    workdir = package / "first_dry_relaxation"
    workdir.mkdir(parents=True)
    mdp = workdir / "first_dry_annealing_11ns.mdp"
    coordinates = workdir / "first_dry_em.gro"
    topology = workdir / "topol.top"
    mdp.write_text("dt=0.001\nnsteps=11000000\n", encoding="utf-8")
    coordinates.write_text("probe\n0\n1 1 1\n", encoding="utf-8")
    topology.write_text("[ system ]\nprobe\n", encoding="utf-8")
    (workdir / "first_dry_annealing_11ns.cpt").write_text(
        "checkpoint", encoding="utf-8"
    )
    (workdir / "first_dry_annealing_11ns_restart_provenance.json").write_text(
        json.dumps(
            {
                "mdp_sha256": "old-byte-hash",
                "mdp_semantic_sha256": mdp_semantic_sha256(mdp),
                "coordinates_sha256": _sha256(coordinates),
                "topology_sha256": "old-byte-hash",
                "topology_semantic_sha256": topology_semantic_sha256(topology),
            }
        ),
        encoding="utf-8",
    )

    result = evaluate_first_dry_checkpoint(package)

    assert result["status"] == "resumable"
    assert result["checks"]["coordinates_byte_identical"] is True
    assert result["checks"]["mdp_compatible"] is True
    assert result["checks"]["topology_compatible"] is True


def test_completed_first_dry_rejects_physical_mdp_change_without_mutation(
    tmp_path: Path,
) -> None:
    package = tmp_path / "package"
    workdir = package / "first_dry_relaxation"
    workdir.mkdir(parents=True)
    input_pdb = package / "packed.pdb"
    terminal = workdir / "first_dry_post_em.gro"
    topology = workdir / "topol.top"
    wall = workdir / "crosspargen_wall_atomtypes.itp"
    staged_em = workdir / "first_dry_em.mdp"
    staged_anneal = workdir / "first_dry_annealing_11ns.mdp"
    expected_em = tmp_path / "expected_em.mdp"
    expected_anneal = tmp_path / "expected_anneal.mdp"
    input_pdb.write_text("END\n", encoding="utf-8")
    terminal.write_text("relaxed\n0\n1 1 1\n", encoding="utf-8")
    wall.write_text(
        "[ atomtypes ]\nW W 0.0 0.0 A 0.3190 0.6500\n",
        encoding="utf-8",
    )
    topology.write_text(
        '#include "crosspargen_wall_atomtypes.itp"\n[ system ]\nprobe\n',
        encoding="utf-8",
    )
    common_em = "integrator=steep\nnwall=2\nwall-atomtype=W W\n"
    staged_em.write_text(common_em, encoding="utf-8")
    expected_em.write_text(common_em, encoding="utf-8")
    staged_anneal.write_text(
        "integrator=md\ndt=0.001\nnsteps=11000000\nnwall=2\nwall-atomtype=W W\n",
        encoding="utf-8",
    )
    expected_anneal.write_text(
        "integrator=md\ndt=0.002\nnsteps=11000000\nnwall=2\nwall-atomtype=W W\n",
        encoding="utf-8",
    )
    audit_path = package / "first_dry_relaxation_audit.json"
    audit_path.write_text(
        json.dumps(
            {
                "accepted": True,
                "uncrosslinked_input_pdb_sha256": _sha256(input_pdb),
                "boundary_contract": {"pbc": "xy", "box_height_nm": 1.0},
                "post_em": {"success": True},
                "relaxed_structure": str(terminal),
                "relaxed_topology": str(topology),
            }
        ),
        encoding="utf-8",
    )
    before = {path: _sha256(path) for path in (audit_path, terminal, topology)}

    result = evaluate_completed_first_dry(
        package,
        input_pdb=input_pdb,
        expected_em_mdp=expected_em,
        expected_anneal_mdp=expected_anneal,
        geometry_mode="dry_2d_membrane",
        target_box_height_nm=1.0,
    )

    assert result["status"] == "stale"
    assert result["checks"]["mdp_semantics_compatible"] is False
    assert {path: _sha256(path) for path in before} == before
    assert not list(package.rglob("*.stale_provenance_*"))


@pytest.mark.parametrize("system", ["091", "181", "271", "361"])
def test_resume_plan_is_idempotent_and_blocks_target_mismatch_without_archiving(
    tmp_path: Path, system: str
) -> None:
    package = tmp_path / system / "package"
    package.mkdir(parents=True)
    marker = package / "valuable_completed_stage.cpt"
    marker.write_text("do not mutate", encoding="utf-8")
    (package / "target_system.json").write_text(
        json.dumps(
            {
                "target_fingerprint": "different-target",
                "chains": 10,
                "cus_per_chain": 150,
                "crosslinks": 120,
                "geometry_mode": "dry_2d_membrane",
            }
        ),
        encoding="utf-8",
    )
    expected_em = tmp_path / "em.mdp"
    expected_anneal = tmp_path / "anneal.mdp"
    expected_em.write_text("integrator=steep\n", encoding="utf-8")
    expected_anneal.write_text("integrator=md\n", encoding="utf-8")
    before = _sha256(marker)

    kwargs = dict(
        expected_target_fingerprint="expected-target",
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=0,
        geometry_mode="dry_2d_membrane",
        target_box_height_nm=10.0,
        expected_em_mdp=expected_em,
        expected_anneal_mdp=expected_anneal,
        execute_topology=True,
        execute_cleanup=True,
        execute_formal_annealing=True,
        anneal_until_energy_saturated=True,
    )
    first = build_dry2d_resume_plan(package, **kwargs)
    second = build_dry2d_resume_plan(package, **kwargs)

    assert first["accepted"] is False
    assert first["blocker"] == "target_system_fingerprint_mismatch"
    assert first["decision_fingerprint"] == second["decision_fingerprint"]
    assert _sha256(marker) == before
    assert not list(package.rglob("*.stale_provenance_*"))


def test_completed_packing_is_reused_without_calling_packer(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    package = tmp_path / "package"
    output_dir = package / "uncrosslinked_dry_membrane"
    output_dir.mkdir(parents=True)
    chain = tmp_path / "chain.pdb"
    chain.write_text("ATOM      1  C1  RES A   1       0.000   0.000   0.000\n", encoding="ascii")
    chain_audit = tmp_path / "chain.audit.json"
    chain_audit.write_text('{"accepted": true}\n', encoding="utf-8")
    source_contract = tmp_path / "source.json"
    source_contract.write_text('{"accepted": true}\n', encoding="utf-8")
    output_pdb = output_dir / "uncrosslinked_dry_membrane.pdb"
    output_gro = output_dir / "uncrosslinked_dry_membrane.gro"
    output_pdb.write_text("packed\n", encoding="utf-8")
    output_gro.write_text("packed\n0\n10 10 10\n", encoding="utf-8")
    source = {
        "system": "TEST",
        "chain_pdb_path": str(chain),
        "chain_audit_path": str(chain_audit),
        "chain_audit_payload": {"residue_count": 150},
        "chain_pdb_sha256": _sha256(chain),
        "contract": str(source_contract),
        "legacy_box_nm": None,
        "box_provenance": {},
    }
    preflight = {
        "accepted": True,
        "packing_policy_version": dry2d.INITIAL_PACKING_POLICY_VERSION,
        "box_nm": [20.0, 20.0, 10.0],
        "box_provenance": {"source": "calculated_initial_packing"},
        "failures": [],
    }
    audit = {
        "accepted": True,
        "chain_count": 10,
        "cus_per_chain": 150,
        "candidate_index": 0,
        "geometry_mode": "dry_2d_membrane",
        "pbc_dimensions": "xy",
        "random_seed": dry2d.DEFAULT_PACKING_RANDOM_SEED,
        "chain_source_pdb_sha256": _sha256(chain),
        "box_nm": [20.0, 20.0, 10.0],
        "box_A": [200.0, 200.0, 100.0],
        "initial_packing_box_preflight": preflight,
        "pdb": "/scratch/old-job/work/run/package/uncrosslinked_dry_membrane/uncrosslinked_dry_membrane.pdb",
        "gro": "/scratch/old-job/work/run/package/uncrosslinked_dry_membrane/uncrosslinked_dry_membrane.gro",
        "output_pdb": "/scratch/old-job/work/run/package/uncrosslinked_dry_membrane/uncrosslinked_dry_membrane.pdb",
        "output_gro": "/scratch/old-job/work/run/package/uncrosslinked_dry_membrane/uncrosslinked_dry_membrane.gro",
        "chain_pdb": "/scratch/old-job/work/run/package/uncrosslinked_chain_source/chain.pdb",
        "chain_audit": "/scratch/old-job/work/run/package/uncrosslinked_chain_source/chain.audit.json",
        "chain_source_contract": "/scratch/old-job/work/run/package/uncrosslinked_chain_source/source.json",
        "output_sha256": {
            "pdb": _sha256(output_pdb),
            "gro": _sha256(output_gro),
        },
    }
    (package / "uncrosslinked_dry_build_audit.json").write_text(
        json.dumps(audit), encoding="utf-8"
    )
    monkeypatch.setattr(dry2d, "load_uncrosslinked_chain_source", lambda _: source)
    monkeypatch.setattr(dry2d, "initial_packing_box_preflight", lambda **_: preflight)
    monkeypatch.setattr(
        dry2d,
        "pack_uncrosslinked_chains",
        lambda **_: (_ for _ in ()).throw(AssertionError("packing must be reused")),
    )

    result = dry2d.build_uncrosslinked_dry_membrane(
        package,
        chains=10,
        cus_per_chain=150,
        box_height_nm=10.0,
        candidate_index=0,
        box_nm=(20.0, 20.0, 10.0),
        target_system_fingerprint="target",
    )

    assert result["accepted"] is True
    assert result["reused_existing_completed_stage"] is True
    assert result["resume_status"] == "migrated_valid"
    assert result["pdb"] == "uncrosslinked_dry_membrane/uncrosslinked_dry_membrane.pdb"
    assert result["gro"] == "uncrosslinked_dry_membrane/uncrosslinked_dry_membrane.gro"
    assert result["output_pdb"] == result["pdb"]
    assert result["output_gro"] == result["gro"]
    assert result["chain_pdb"] == str(chain.resolve())
    assert result["resume_path_migration"]["accepted"] is True
    assert result["resume_path_migration"]["output_hashes_verified"] is True
    assert result["resume_path_migration"]["previous_paths"]["pdb"].startswith(
        "/scratch/old-job/"
    )
    written = json.loads(
        (package / "uncrosslinked_dry_build_audit.json").read_text(encoding="utf-8")
    )
    assert not Path(written["pdb"]).is_absolute()
    assert not Path(written["gro"]).is_absolute()

    first_relaxation = dry2d.write_first_relaxation_plan(
        package,
        unlinked_audit=result,
        execute=False,
        geometry_mode="dry_2d_membrane",
        target_box_height_nm=10.0,
        expected_target_fingerprint="target",
    )
    assert first_relaxation["uncrosslinked_input_pdb_sha256"] == _sha256(output_pdb)


def test_raw_build_and_topology_gate_reuse_require_matching_provenance(
    tmp_path: Path,
) -> None:
    package = tmp_path / "package"
    raw_dir = package / "crosslinked_full_2d_raw"
    probe_dir = raw_dir / "pdb2gmx_probe_current_resp"
    probe_dir.mkdir(parents=True)
    raw_pdb = raw_dir / "crosslinked_full_2d_raw.pdb"
    inventory = raw_dir / "full_residue_inventory.csv"
    insertion_map = raw_dir / "full_crosslink_insertion_map.csv"
    topology_path = probe_dir / "system091_topol.top"
    coordinates_path = probe_dir / "system091_pdb2gmx.gro"
    raw_pdb.write_text("END\n", encoding="utf-8")
    inventory.write_text("residue\n", encoding="utf-8")
    insertion_map.write_text("link_id\n", encoding="utf-8")
    topology_path.write_text(
        '#ifdef POSRES\n#include "posre.itp"\n#endif\n[ system ]\nprobe\n',
        encoding="utf-8",
    )
    (probe_dir / "posre.itp").write_text(
        "[ position_restraints ]\n1 1 1000 1000 1000\n",
        encoding="utf-8",
    )
    coordinates_path.write_text("probe\n0\n30 30 10\n", encoding="utf-8")
    (raw_dir / "topol.top").write_text(
        topology_path.read_text(encoding="utf-8"), encoding="utf-8"
    )
    (raw_dir / "posre.itp").write_text(
        (probe_dir / "posre.itp").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    (raw_dir / "conf.gro").write_text(
        coordinates_path.read_text(encoding="utf-8"), encoding="utf-8"
    )
    selector = {
        "selector_reused": True,
        "plan_provenance": {
            "version": "selector-v1",
            "selector_config": {"chains": 10, "crosslinks": 120},
            "source_gro": "/source.gro",
            "source_gro_sha256": "source-hash",
            "selector_implementation_sha256": "implementation-hash",
            "selector_reference_sha256": "reference-hash",
            "output_sha256": {"selection": "selection-hash"},
        },
    }
    raw = dry2d._record_raw_build_resume_provenance(
        package,
        {
            "success": True,
            "full_all_atom_membrane_built": True,
            "raw_pdb": str(raw_pdb),
            "residue_inventory": str(inventory),
            "crosslink_insertion_map": str(insertion_map),
            "chains": 10,
            "cus_per_chain": 150,
            "crosslinks": 120,
            "candidate_index": 0,
            "geometry_mode": "dry_2d_membrane",
            "crosslinker_z_bounds_passed": True,
        },
        selector,
        target_system_fingerprint="target",
    )
    legacy_selector_fingerprint = raw["resume_provenance"][
        "selector_plan_fingerprint"
    ]
    selector["plan_provenance"]["source_gro"] = "first_dry_relaxation/source.gro"
    selector["legacy_selector_plan_fingerprint"] = legacy_selector_fingerprint
    selector["provenance_validation"] = {"accepted": True}
    selector["provenance_migration"] = {"applied": True}
    reused_raw = dry2d._reuse_all_atom_raw_build(
        package,
        selector=selector,
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=0,
        geometry_mode="dry_2d_membrane",
        target_system_fingerprint="target",
    )

    assert reused_raw is not None
    assert reused_raw["reused_existing_completed_stage"] is True
    assert reused_raw["selector_provenance_migration"] == {"applied": True}

    dry2d._record_topology_gate_resume_provenance(
        package,
        {
            "success": True,
            "system": "091",
            "expected_counterions_cl": 240,
            "missing_params": 0,
            "raw_pdb": str(raw_pdb),
            "topology": str(topology_path),
            "coordinates": str(coordinates_path),
        },
        raw=raw,
        pbc_dimensions="xy",
        target_system_fingerprint="target",
    )
    (raw_dir / "posre.itp").unlink()
    reused_topology = dry2d._reuse_topology_gate(
        package,
        raw=reused_raw,
        system="091",
        expected_counterions=240,
        pbc_dimensions="xy",
        target_system_fingerprint="target",
    )

    assert reused_topology is not None
    assert reused_topology["reused_existing_completed_stage"] is True
    assert (raw_dir / "posre.itp").is_file()
    assert reused_topology["topology_bundle_resume_migration"]["applied"] is True

    inventory.write_text("changed\n", encoding="utf-8")
    assert (
        dry2d._reuse_all_atom_raw_build(
            package,
            selector=selector,
            chains=10,
            cus_per_chain=150,
            crosslinks=120,
            candidate_index=0,
            geometry_mode="dry_2d_membrane",
            target_system_fingerprint="target",
        )
        is None
    )


def test_system091_style_plan_resumes_after_post_lammps_at_final_em(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    package = tmp_path / "system091" / "package"
    packing_dir = package / "uncrosslinked_dry_membrane"
    first_dir = package / "first_dry_relaxation"
    post_dir = package / "cleanup_profiles" / "post_crosslink_product"
    workdir = post_dir / "workdir"
    for path in (packing_dir, first_dir, workdir):
        path.mkdir(parents=True, exist_ok=True)
    target_fingerprint = "system091-target"
    (package / "target_system.json").write_text(
        json.dumps(
            {
                "target_fingerprint": target_fingerprint,
                "chains": 10,
                "cus_per_chain": 150,
                "crosslinks": 120,
                "geometry_mode": "dry_2d_membrane",
            }
        ),
        encoding="utf-8",
    )
    packed_pdb = packing_dir / "uncrosslinked_dry_membrane.pdb"
    packed_gro = packing_dir / "uncrosslinked_dry_membrane.gro"
    packed_pdb.write_text("END\n", encoding="utf-8")
    packed_gro.write_text("packed\n0\n30 30 10\n", encoding="utf-8")
    (package / "uncrosslinked_dry_build_audit.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "pdb": str(packed_pdb),
                "gro": str(packed_gro),
                "chain_count": 10,
                "cus_per_chain": 150,
                "candidate_index": 0,
                "geometry_mode": "dry_2d_membrane",
                "target_system_fingerprint": target_fingerprint,
            }
        ),
        encoding="utf-8",
    )
    expected_em = tmp_path / "expected_em.mdp"
    expected_anneal = tmp_path / "expected_anneal.mdp"
    expected_em.write_text("integrator=steep\nnwall=2\nwall-atomtype=W W\n", encoding="utf-8")
    expected_anneal.write_text("integrator=md\nnwall=2\nwall-atomtype=W W\n", encoding="utf-8")
    (first_dir / "first_dry_em.mdp").write_bytes(expected_em.read_bytes())
    (first_dir / "first_dry_annealing_11ns.mdp").write_bytes(
        expected_anneal.read_bytes()
    )
    (first_dir / "crosspargen_wall_atomtypes.itp").write_text(
        "[ atomtypes ]\nW W 0.0 0.0 A 0.3190 0.6500\n",
        encoding="utf-8",
    )
    topology = first_dir / "topol.top"
    topology.write_text(
        '#include "crosspargen_wall_atomtypes.itp"\n[ system ]\nprobe\n',
        encoding="utf-8",
    )
    terminal = first_dir / "first_dry_post_em.gro"
    terminal.write_text("relaxed\n0\n30 30 10\n", encoding="utf-8")
    (package / "first_dry_relaxation_audit.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "executed": True,
                "uncrosslinked_input_pdb_sha256": _sha256(packed_pdb),
                "target_system_fingerprint": target_fingerprint,
                "boundary_contract": {"pbc": "xy", "box_height_nm": 10.0},
                "post_em": {"success": True},
                "relaxed_structure": str(terminal),
                "relaxed_topology": str(topology),
            }
        ),
        encoding="utf-8",
    )
    pre_crosslink = (
        package
        / "cleanup_profiles"
        / "pre_crosslink_source"
        / "cleanup_profile_audit.json"
    )
    pre_crosslink.parent.mkdir(parents=True)
    pre_crosslink.write_text(json.dumps({"accepted": True}), encoding="utf-8")
    (package / "candidate_selection_report.csv").write_text(
        "link_id\n1\n", encoding="utf-8"
    )
    (package / "membrane_plan_resolution_audit.json").write_text(
        json.dumps({"accepted": True}), encoding="utf-8"
    )
    raw_dir = package / "crosslinked_full_2d_raw"
    raw_dir.mkdir()
    raw_pdb = raw_dir / "crosslinked_full_2d_raw.pdb"
    inventory = raw_dir / "full_residue_inventory.csv"
    insertion_map = raw_dir / "full_crosslink_insertion_map.csv"
    probe_dir = raw_dir / "pdb2gmx_probe_current_resp"
    probe_dir.mkdir()
    probe_topology = probe_dir / "system091_topol.top"
    probe_coordinates = probe_dir / "system091_pdb2gmx.gro"
    raw_conf = raw_dir / "conf.gro"
    raw_topology = raw_dir / "topol.top"
    for path, text in (
        (raw_pdb, "END\n"),
        (inventory, "residue\n"),
        (insertion_map, "link_id\n"),
        (
            probe_topology,
            '#ifdef POSRES\n#include "posre.itp"\n#endif\n[ system ]\nprobe\n',
        ),
        (probe_coordinates, "probe\n0\n30 30 10\n"),
        (raw_conf, "neutral\n0\n30 30 10\n"),
        (
            raw_topology,
            '#ifdef POSRES\n#include "posre.itp"\n#endif\n[ system ]\nprobe\n',
        ),
    ):
        path.write_text(text, encoding="utf-8")
    probe_posre = probe_dir / "posre.itp"
    probe_posre.write_text(
        "[ position_restraints ]\n1 1 1000 1000 1000\n",
        encoding="utf-8",
    )
    (package / "full_raw_build_audit.json").write_text(
        json.dumps(
            {
                "success": True,
                "raw_pdb": str(raw_pdb),
                "residue_inventory": str(inventory),
                "crosslink_insertion_map": str(insertion_map),
            }
        ),
        encoding="utf-8",
    )
    (package / "copolymer_topology_audit.json").write_text(
        json.dumps(
            {
                "success": True,
                "topology": str(probe_topology),
                "coordinates": str(probe_coordinates),
                "resume_provenance": {
                    "topology_sha256": _sha256(probe_topology),
                },
            }
        ),
        encoding="utf-8",
    )
    insertion_config = {
        "system": "091",
        "count": 0,
        "pbc_dimensions": "xy",
        "placement_seed": 5912,
        "minimum_requested_distance_nm": 0.35,
    }
    (package / "system091_counterion_insertion_audit.json").write_text(
        json.dumps(
            {
                "passed": True,
                "output_gro": str(raw_conf),
                "output_topology": str(raw_topology),
                "counterion_count": 0,
                "pbc_dimensions": "xy",
                "counterion_insertion_policy_version": (
                    COUNTERION_INSERTION_POLICY_VERSION
                ),
                "wall_clearance_policy_version": (
                    DRY2D_WALL_CLEARANCE_POLICY_VERSION
                ),
                "required_wall_clearance_nm": 0.25,
                "pre_insertion_centering": {"accepted": True},
                "insertion_config": insertion_config,
                "insertion_config_sha256": stable_sha256(insertion_config),
                "source_gro_lineage": {"migration_verified": True},
                "source_topology_sha256_before_insertion": _sha256(
                    probe_topology
                ),
                "output_gro_sha256": _sha256(raw_conf),
                "output_topology_sha256": _sha256(raw_topology),
            }
        ),
        encoding="utf-8",
    )
    post_lammps = post_dir / "soft_min_z_centered.gro"
    post_lammps.write_text("soft\n0\n30 30 10\n", encoding="utf-8")
    formal_lammps_dir = post_dir / "make_dry_style_cleanup"
    formal_lammps_dir.mkdir()
    (formal_lammps_dir / "lammps_stage_audit.json").write_text(
        json.dumps({"success": True, "engine_health": {"passed": True}}),
        encoding="utf-8",
    )
    (post_dir / "make_dry_precleanup_audit.json").write_text(
        json.dumps(
            {
                "success": True,
                "output_gro": str(post_lammps),
                "source_hashes": {
                    "gro_sha256": _sha256(raw_conf),
                    "top_sha256": _sha256(raw_topology),
                    "lammps_semantic_top_sha256": (
                        lammps_topology_semantic_sha256(raw_topology)
                    ),
                },
                "run_steps": 200000,
                "target_box_height_nm": 10.0,
                "fixed_z_box_policy_version": FIXED_Z_BOX_POLICY_VERSION,
                "lammps_wall_model_version": DRY2D_LAMMPS_WALL_MODEL_VERSION,
            }
        ),
        encoding="utf-8",
    )
    pre_em = workdir / "cleanup_pre_em_box_restored.gro"
    pre_em.write_text("repaired\n0\n30 30 10\n", encoding="utf-8")
    (post_dir / "cleanup_loop_audit.json").write_text(
        json.dumps(
            {
                "pre_em_gro": pre_em.name,
                "pre_em_qc": {
                    "gro": pre_em.name,
                    "accepted_geometry": True,
                    "bond": {"fail_count": 0},
                    "detect": {"piercing_count": 0},
                },
                "em_attempts": [{"input_gro": pre_em.name}],
            }
        ),
        encoding="utf-8",
    )
    identity_ok = {"value": True}
    monkeypatch.setattr(
        "crosspargen.dry2d_resume.assess_legacy_geometry_candidate_identity",
        lambda *_args, **_kwargs: {
            "accepted": identity_ok["value"],
            "failures": (
                []
                if identity_ok["value"]
                else ["candidate_current_topology_bond_graph_mismatch"]
            ),
        },
    )

    plan = build_dry2d_resume_plan(
        package,
        expected_target_fingerprint=target_fingerprint,
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=0,
        geometry_mode="dry_2d_membrane",
        target_box_height_nm=10.0,
        expected_em_mdp=expected_em,
        expected_anneal_mdp=expected_anneal,
        execute_topology=True,
        execute_cleanup=True,
        execute_formal_annealing=True,
        anneal_until_energy_saturated=True,
        expected_counterions=0,
    )

    assert plan["accepted"] is True
    assert plan["selected_resume_boundary"] == "pre_em_geometry_repair"
    topology_stage = next(
        row for row in plan["stages"] if row["stage"] == "pdb2gmx_topology_gate"
    )
    assert topology_stage["status"] == "migrated_valid"
    assert topology_stage["migration_planned"] is True
    assert not (raw_dir / "posre.itp").exists()
    assert "first_dry_11ns_annealing" in plan["reuse_stages"]
    assert "post_crosslink_lammps_cleanup" not in plan["reuse_stages"]
    initial_post_lammps = next(
        row
        for row in plan["stages"]
        if row["stage"] == "post_crosslink_lammps_cleanup"
    )
    assert initial_post_lammps["status"] == "superseded_pending_validation"
    assert initial_post_lammps["action"] == "validate_downstream_checkpoint"
    pre_em_stage = next(
        row for row in plan["stages"] if row["stage"] == "pre_em_geometry_repair"
    )
    assert pre_em_stage["status"] == "migrated_pending_validation"
    assert pre_em_stage["action"] == "run_fresh_pre_em_qc"

    lammps_wrapper_path = post_dir / "make_dry_precleanup_audit.json"
    lammps_wrapper = json.loads(lammps_wrapper_path.read_text(encoding="utf-8"))
    lammps_wrapper["source_hashes"]["gro_sha256"] = "legacy-source-no-longer-published"
    lammps_wrapper_path.write_text(json.dumps(lammps_wrapper), encoding="utf-8")
    downstream_plan = build_dry2d_resume_plan(
        package,
        expected_target_fingerprint=target_fingerprint,
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=0,
        geometry_mode="dry_2d_membrane",
        target_box_height_nm=10.0,
        expected_em_mdp=expected_em,
        expected_anneal_mdp=expected_anneal,
        execute_topology=True,
        execute_cleanup=True,
        execute_formal_annealing=True,
        anneal_until_energy_saturated=True,
        expected_counterions=0,
    )
    assert downstream_plan["selected_resume_boundary"] == "pre_em_geometry_repair"
    downstream_lammps = next(
        row
        for row in downstream_plan["stages"]
        if row["stage"] == "post_crosslink_lammps_cleanup"
    )
    assert downstream_lammps["status"] == "superseded_pending_validation"
    assert downstream_lammps["action"] == "validate_downstream_checkpoint"
    assert "post_crosslink_lammps_cleanup" not in downstream_plan["reuse_stages"]

    checkpoint_graph = gromacs_bond_graph_identity(probe_topology)
    checkpoint_semantic = lammps_topology_semantic_sha256(probe_topology)
    checkpoint = write_geometry_checkpoint(
        post_dir / "geometry_repair",
        iteration=5,
        input_gro=pre_em,
        output_gro=pre_em,
        topology=probe_topology,
        qc={"accepted": False},
        accepted=False,
        kind="geometry_repair_round",
        physical_context={
            "pbc_dimensions": "xy",
            "target_box_height_nm": 10.0,
            "wall_model_version": DRY2D_LAMMPS_WALL_MODEL_VERSION,
            "counterion_count": 0,
            "counterion_source_gro_sha256": "superseded-upstream-hash",
            "topology_lammps_semantic_sha256": checkpoint_semantic,
            "topology_bond_graph_sha256": checkpoint_graph["bond_graph_sha256"],
        },
        runtime_resources={"lammps_ranks": 8},
        previous_checkpoint_id=None,
    )
    identity_ok["value"] = False
    checkpoint_plan = build_dry2d_resume_plan(
        package,
        expected_target_fingerprint=target_fingerprint,
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=0,
        geometry_mode="dry_2d_membrane",
        target_box_height_nm=10.0,
        expected_em_mdp=expected_em,
        expected_anneal_mdp=expected_anneal,
        execute_topology=True,
        execute_cleanup=True,
        execute_formal_annealing=True,
        anneal_until_energy_saturated=True,
        expected_counterions=0,
    )
    checkpoint_lammps = next(
        row
        for row in checkpoint_plan["stages"]
        if row["stage"] == "post_crosslink_lammps_cleanup"
    )
    checkpoint_pre_em = next(
        row
        for row in checkpoint_plan["stages"]
        if row["stage"] == "pre_em_geometry_repair"
    )
    assert checkpoint_plan["selected_resume_boundary"] == (
        "pre_em_geometry_repair"
    )
    assert checkpoint_lammps["action"] == "validate_downstream_checkpoint"
    assert checkpoint_lammps["reasons"] == [
        "front_loaded_make_dry_soft_npt_is_superseded_by_local_first_policy; "
        "validate_the_downstream_geometry_candidate"
    ]
    assert checkpoint_pre_em["status"] == "resumable"
    assert checkpoint_pre_em["action"] == "resume_next_iteration"
    assert checkpoint_pre_em["compatible_geometry_checkpoint"][
        "checkpoint_id"
    ] == checkpoint["checkpoint_id"]

    counterion_audit_path = (
        package / "system091_counterion_insertion_audit.json"
    )
    counterion_audit_backup = tmp_path / "counterion_audit.backup"
    counterion_audit_path.replace(counterion_audit_backup)
    checkpoint_only_plan = build_dry2d_resume_plan(
        package,
        expected_target_fingerprint=target_fingerprint,
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=0,
        geometry_mode="dry_2d_membrane",
        target_box_height_nm=10.0,
        expected_em_mdp=expected_em,
        expected_anneal_mdp=expected_anneal,
        execute_topology=True,
        execute_cleanup=True,
        execute_formal_annealing=True,
        anneal_until_energy_saturated=True,
        expected_counterions=0,
    )
    checkpoint_counterions = next(
        row
        for row in checkpoint_only_plan["stages"]
        if row["stage"] == "counterion_insertion"
    )
    assert checkpoint_counterions["status"] == "superseded_pending_validation"
    assert checkpoint_counterions["action"] == "validate_downstream_checkpoint"
    assert checkpoint_only_plan["selected_resume_boundary"] == (
        "pre_em_geometry_repair"
    )
    counterion_audit_backup.replace(counterion_audit_path)

    shutil.rmtree(post_dir / "geometry_repair")
    mismatched_plan = build_dry2d_resume_plan(
        package,
        expected_target_fingerprint=target_fingerprint,
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=0,
        geometry_mode="dry_2d_membrane",
        target_box_height_nm=10.0,
        expected_em_mdp=expected_em,
        expected_anneal_mdp=expected_anneal,
        execute_topology=True,
        execute_cleanup=True,
        execute_formal_annealing=True,
        anneal_until_energy_saturated=True,
        expected_counterions=0,
    )
    assert mismatched_plan["selected_resume_boundary"] == (
        "pre_em_geometry_repair"
    )
    mismatched_post_lammps = next(
        row
        for row in mismatched_plan["stages"]
        if row["stage"] == "post_crosslink_lammps_cleanup"
    )
    assert mismatched_post_lammps["status"] == "policy_skipped"
    assert mismatched_post_lammps["action"] == "skip"
    mismatched_pre_em = next(
        row
        for row in mismatched_plan["stages"]
        if row["stage"] == "pre_em_geometry_repair"
    )
    assert mismatched_pre_em["status"] == "stale"
    assert "legacy_candidate_topology_coordinate_mapping_unproven" in (
        mismatched_pre_em["reasons"]
    )

    topology_audit_path = package / "copolymer_topology_audit.json"
    topology_audit = json.loads(topology_audit_path.read_text(encoding="utf-8"))
    topology_audit["resume_provenance"]["topology_sha256"] = "untrusted"
    topology_audit_path.write_text(json.dumps(topology_audit), encoding="utf-8")
    stale_plan = build_dry2d_resume_plan(
        package,
        expected_target_fingerprint=target_fingerprint,
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_index=0,
        geometry_mode="dry_2d_membrane",
        target_box_height_nm=10.0,
        expected_em_mdp=expected_em,
        expected_anneal_mdp=expected_anneal,
        execute_topology=True,
        execute_cleanup=True,
        execute_formal_annealing=True,
        anneal_until_energy_saturated=True,
        expected_counterions=0,
    )
    assert stale_plan["selected_resume_boundary"] == "pdb2gmx_topology_gate"
    assert not (raw_dir / "posre.itp").exists()
