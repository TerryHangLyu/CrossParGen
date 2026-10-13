from __future__ import annotations

import json
from pathlib import Path

from crosspargen.dry2d_stage_resume import (
    assess_geometry_checkpoint_target,
    assess_legacy_geometry_candidate_identity,
    counterion_covalent_topology_semantic_sha256,
    completed_geometry_checkpoints,
    evaluate_lammps_cleanup_resume,
    gromacs_bond_graph_identity,
    lammps_data_bond_graph_identity,
    lammps_topology_semantic_sha256,
    sha256_file,
    write_geometry_checkpoint,
)
from crosspargen.fixed_z_box import DRY2D_LAMMPS_WALL_MODEL_VERSION


def test_incomplete_next_geometry_iteration_keeps_last_completed_checkpoint(
    tmp_path: Path,
) -> None:
    root = tmp_path / "geometry_repair"
    input_gro = tmp_path / "input.gro"
    output_gro = tmp_path / "output.gro"
    topology = tmp_path / "topol.top"
    input_gro.write_text("input\n0\n1 1 10\n", encoding="ascii")
    output_gro.write_text("output\n0\n1 1 10\n", encoding="ascii")
    topology.write_text("[ system ]\ntest\n", encoding="ascii")
    complete = write_geometry_checkpoint(
        root,
        iteration=0,
        input_gro=input_gro,
        output_gro=output_gro,
        topology=topology,
        qc={"accepted": False},
        accepted=False,
        kind="geometry_repair_round",
        physical_context={"wall_model": "test"},
        runtime_resources={"lammps_ranks": 12},
        previous_checkpoint_id=None,
    )
    interrupted = root / "iteration_001"
    interrupted.mkdir()
    (interrupted / "output.gro").write_text(
        "partial\n0\n1 1 10\n", encoding="ascii"
    )
    (interrupted / "completed_audit.json").write_text(
        json.dumps({"completed": False, "output_gro": str(interrupted / "output.gro")}),
        encoding="utf-8",
    )

    rows = completed_geometry_checkpoints(root)

    assert [row["iteration"] for row in rows] == [0]
    assert rows[0]["checkpoint_id"] == complete["checkpoint_id"]


def test_checkpoint_runtime_resources_do_not_enter_physical_identity(
    tmp_path: Path,
) -> None:
    root = tmp_path / "geometry_repair"
    input_gro = tmp_path / "input.gro"
    output_gro = tmp_path / "output.gro"
    topology = tmp_path / "topol.top"
    input_gro.write_text("input\n0\n1 1 10\n", encoding="ascii")
    output_gro.write_text("output\n0\n1 1 10\n", encoding="ascii")
    topology.write_text("[ system ]\ntest\n", encoding="ascii")
    first = write_geometry_checkpoint(
        root,
        iteration=0,
        input_gro=input_gro,
        output_gro=output_gro,
        topology=topology,
        qc={"accepted": True},
        accepted=True,
        kind="geometry_repair_round",
        physical_context={"wall_model": "same"},
        runtime_resources={"lammps_ranks": 8, "gpu_id": 0},
        previous_checkpoint_id=None,
    )
    second = write_geometry_checkpoint(
        root,
        iteration=1,
        input_gro=input_gro,
        output_gro=output_gro,
        topology=topology,
        qc={"accepted": True},
        accepted=True,
        kind="geometry_repair_round",
        physical_context={"wall_model": "same"},
        runtime_resources={"lammps_ranks": 12, "gpu_id": 7},
        previous_checkpoint_id=None,
    )

    assert first["physical_context_sha256"] == second["physical_context_sha256"]
    assert first["runtime_resources"] != second["runtime_resources"]


def test_completed_checkpoint_rejects_mutated_topology_copy(
    tmp_path: Path,
) -> None:
    root = tmp_path / "geometry_repair"
    input_gro = tmp_path / "input.gro"
    output_gro = tmp_path / "output.gro"
    topology = tmp_path / "topol.top"
    input_gro.write_text("input\n0\n1 1 10\n", encoding="ascii")
    output_gro.write_text("output\n0\n1 1 10\n", encoding="ascii")
    _flat_topology(topology, [(1, 2), (2, 3)])
    checkpoint = write_geometry_checkpoint(
        root,
        iteration=0,
        input_gro=input_gro,
        output_gro=output_gro,
        topology=topology,
        qc={"accepted": True},
        accepted=True,
        kind="geometry_repair_round",
        physical_context={"wall_model": "same"},
        runtime_resources={"lammps_ranks": 8},
        previous_checkpoint_id=None,
    )
    assert completed_geometry_checkpoints(root)

    checkpoint_topology = Path(checkpoint["topology"])
    _flat_topology(checkpoint_topology, [(1, 3), (2, 3)])
    assert completed_geometry_checkpoints(root) == []


def test_geometry_checkpoint_publishes_portable_topology_include_closure(
    tmp_path: Path,
) -> None:
    root = tmp_path / "geometry_repair"
    source = tmp_path / "source"
    source.mkdir()
    input_gro = source / "input.gro"
    output_gro = source / "output.gro"
    topology = source / "topol.top"
    molecule = source / "chain.itp"
    input_gro.write_text("input\n0\n1 1 10\n", encoding="ascii")
    output_gro.write_text("output\n0\n1 1 10\n", encoding="ascii")
    molecule.write_text(
        "[ moleculetype ]\nPOL 3\n[ atoms ]\n"
        "1 C 1 POL C1 1 0 12\n"
        "2 C 1 POL C2 2 0 12\n"
        "[ bonds ]\n1 2 1\n",
        encoding="ascii",
    )
    topology.write_text(
        '#include "chain.itp"\n[ system ]\ntest\n[ molecules ]\nPOL 1\n',
        encoding="ascii",
    )

    checkpoint = write_geometry_checkpoint(
        root,
        iteration=0,
        input_gro=input_gro,
        output_gro=output_gro,
        topology=topology,
        qc={"accepted": True},
        accepted=True,
        kind="geometry_repair_round",
        physical_context={"wall_model": "same"},
        runtime_resources={"lammps_ranks": 8},
        previous_checkpoint_id=None,
    )

    iteration = root / "iteration_000"
    persisted = json.loads(
        (iteration / "completed_audit.json").read_text(encoding="utf-8")
    )
    assert persisted["output_gro"] == "output.gro"
    assert persisted["topology"] == "topology.top"
    assert (iteration / "chain.itp").is_file()
    assert Path(checkpoint["topology"]) == iteration / "topology.top"
    completed = completed_geometry_checkpoints(root)
    assert len(completed) == 1
    assert Path(completed[0]["output_gro"]) == iteration / "output.gro"

    (iteration / "chain.itp").unlink()
    assert completed_geometry_checkpoints(root) == []


def test_atomic_checkpoint_target_validation_is_independent_of_regenerated_upstream(
    tmp_path: Path,
) -> None:
    root = tmp_path / "geometry_repair"
    input_gro = tmp_path / "input.gro"
    output_gro = tmp_path / "output.gro"
    topology = tmp_path / "topol.top"
    gro = (
        "checkpoint\n3\n"
        "    1POL     C1    1   0.100   0.100   5.000\n"
        "    2CL      CL    2   1.000   1.000   4.000\n"
        "    3CL      CL    3   2.000   2.000   6.000\n"
        "3.0 3.0 10.0\n"
    )
    input_gro.write_text(gro, encoding="ascii")
    output_gro.write_text(gro, encoding="ascii")
    topology.write_text(
        "[ moleculetype ]\nPOL 3\n[ atoms ]\n"
        "1 C 1 POL C1 1 0 12\n"
        "[ moleculetype ]\nCL 1\n[ atoms ]\n"
        "1 CL 1 CL CL 1 -1 35.45\n"
        "[ system ]\nprobe\n[ molecules ]\nPOL 1\nCL 2\n",
        encoding="ascii",
    )
    graph = gromacs_bond_graph_identity(topology)
    semantic = lammps_topology_semantic_sha256(topology)
    checkpoint = write_geometry_checkpoint(
        root,
        iteration=0,
        input_gro=input_gro,
        output_gro=output_gro,
        topology=topology,
        qc={"accepted": False},
        accepted=False,
        kind="geometry_repair_round",
        physical_context={
            "pbc_dimensions": "xy",
            "target_box_height_nm": 10.0,
            "wall_model_version": DRY2D_LAMMPS_WALL_MODEL_VERSION,
            "counterion_count": 2,
            "counterion_source_gro_sha256": "older-upstream-byte-hash",
            "topology_lammps_semantic_sha256": semantic,
            "topology_bond_graph_sha256": graph["bond_graph_sha256"],
        },
        runtime_resources={"lammps_ranks": 8},
        previous_checkpoint_id=None,
    )

    accepted = assess_geometry_checkpoint_target(
        checkpoint,
        pbc_dimensions="xy",
        target_box_height_nm=10.0,
        wall_model_version=DRY2D_LAMMPS_WALL_MODEL_VERSION,
        counterion_count=2,
    )
    changed_count = assess_geometry_checkpoint_target(
        checkpoint,
        pbc_dimensions="xy",
        target_box_height_nm=10.0,
        wall_model_version=DRY2D_LAMMPS_WALL_MODEL_VERSION,
        counterion_count=3,
    )

    assert accepted["accepted"] is True
    assert changed_count["accepted"] is False
    assert "counterion_context" in changed_count["failures"]
    assert "counterion_coordinates" in changed_count["failures"]
    assert "counterion_topology" in changed_count["failures"]

    checkpoint["physical_context"]["counterion_count"] = None
    legacy_null_count = assess_geometry_checkpoint_target(
        checkpoint,
        pbc_dimensions="xy",
        target_box_height_nm=10.0,
        wall_model_version=DRY2D_LAMMPS_WALL_MODEL_VERSION,
        counterion_count=2,
    )
    assert legacy_null_count["accepted"] is False
    assert "counterion_context" in legacy_null_count["failures"]


def test_lammps_hash_includes_ion_parameters_but_covalent_comparison_does_not(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source.top"
    output = tmp_path / "output.top"
    ions = tmp_path / "ions.itp"
    source.write_text(
        "[ system ]\ntest\n[ molecules ]\nPOL 1\n", encoding="ascii"
    )
    output.write_text(
        '#include "ions.itp"\n[ system ]\ntest\n[ molecules ]\nPOL 1\nCL 2\n',
        encoding="ascii",
    )
    ions.write_text("[ atomtypes ]\nCL 17 35.45 -1 A 0.4 0.5\n", encoding="ascii")

    assert counterion_covalent_topology_semantic_sha256(source) == (
        counterion_covalent_topology_semantic_sha256(output)
    )
    before = lammps_topology_semantic_sha256(output)
    ions.write_text("[ atomtypes ]\nCL 17 35.45 -1 A 0.5 0.5\n", encoding="ascii")

    assert lammps_topology_semantic_sha256(output) != before


def test_bromide_geometry_checkpoint_uses_recorded_counterion_species(
    tmp_path: Path,
) -> None:
    root = tmp_path / "geometry_repair"
    input_gro = tmp_path / "input.gro"
    output_gro = tmp_path / "output.gro"
    topology = tmp_path / "topol.top"
    gro = (
        "bromide checkpoint\n3\n"
        "    1POL     C1    1   0.100   0.100   5.000\n"
        "    2BR      BR    2   1.000   1.000   4.000\n"
        "    3BR      BR    3   2.000   2.000   6.000\n"
        "3.0 3.0 10.0\n"
    )
    input_gro.write_text(gro, encoding="ascii")
    output_gro.write_text(gro, encoding="ascii")
    topology.write_text(
        "[ moleculetype ]\nPOL 3\n[ atoms ]\n"
        "1 C 1 POL C1 1 0 12\n"
        "[ moleculetype ]\nBR 1\n[ atoms ]\n"
        "1 BR 1 BR BR 1 -1 79.904\n"
        "[ system ]\nprobe\n[ molecules ]\nPOL 1\nBR 2\n",
        encoding="ascii",
    )
    graph = gromacs_bond_graph_identity(topology)
    semantic = lammps_topology_semantic_sha256(topology)
    checkpoint = write_geometry_checkpoint(
        root,
        iteration=0,
        input_gro=input_gro,
        output_gro=output_gro,
        topology=topology,
        qc={"accepted": False},
        accepted=False,
        kind="geometry_repair_round",
        physical_context={
            "pbc_dimensions": "xy",
            "target_box_height_nm": 10.0,
            "wall_model_version": DRY2D_LAMMPS_WALL_MODEL_VERSION,
            "counterion_count": 2,
            "counterion_species": "BR",
            "topology_lammps_semantic_sha256": semantic,
            "topology_bond_graph_sha256": graph["bond_graph_sha256"],
        },
        runtime_resources={"lammps_ranks": 8},
        previous_checkpoint_id=None,
    )

    accepted = assess_geometry_checkpoint_target(
        checkpoint,
        pbc_dimensions="xy",
        target_box_height_nm=10.0,
        wall_model_version=DRY2D_LAMMPS_WALL_MODEL_VERSION,
        counterion_count=2,
        counterion_species="BR",
    )
    wrong_species = assess_geometry_checkpoint_target(
        checkpoint,
        pbc_dimensions="xy",
        target_box_height_nm=10.0,
        wall_model_version=DRY2D_LAMMPS_WALL_MODEL_VERSION,
        counterion_count=2,
        counterion_species="CL",
    )

    assert accepted["accepted"] is True
    assert wrong_species["accepted"] is False
    assert "counterion_context" in wrong_species["failures"]
    assert "counterion_coordinates" in wrong_species["failures"]


def _flat_topology(path: Path, bonds: list[tuple[int, int]]) -> None:
    path.write_text(
        "[ moleculetype ]\nPOL 3\n[ atoms ]\n"
        "1 C 1 POL C1 1 0 12\n"
        "2 C 1 POL C2 2 0 12\n"
        "3 C 1 POL C3 3 0 12\n"
        "[ bonds ]\n"
        + "".join(f"{a} {b} 1\n" for a, b in bonds)
        + "[ system ]\ntest\n[ molecules ]\nPOL 1\n",
        encoding="ascii",
    )


def _lammps_data(path: Path, bonds: list[tuple[int, int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "LAMMPS data\n\n3 atoms\n2 bonds\n\n"
        "Atoms # full\n\n"
        "1 1 1 0 0 0 0\n2 1 1 0 1 0 0\n3 1 1 0 2 0 0\n\n"
        "Bonds\n\n"
        + "".join(f"{index} 1 {a} {b}\n" for index, (a, b) in enumerate(bonds, 1)),
        encoding="ascii",
    )


def test_lammps_resume_rejects_mutable_formal_topology_as_legacy_identity(
    tmp_path: Path,
) -> None:
    stage = tmp_path / "post_crosslink_product"
    formal = stage / "make_dry_style_cleanup"
    formal.mkdir(parents=True)
    old_top = tmp_path / "old.top"
    current_top = tmp_path / "current.top"
    _flat_topology(old_top, [(1, 2), (2, 3)])
    _flat_topology(current_top, [(1, 3), (2, 3)])
    # Mutable staging was overwritten with the current topology after the old
    # coordinates had completed.  It must not authenticate the old result.
    (formal / "topol.top").write_bytes(current_top.read_bytes())
    final_data = formal / "intermol" / "soft_min.lammps-data"
    _lammps_data(final_data, [(1, 2), (2, 3)])
    output = formal / "soft_min_z_centered.gro"
    output.write_text("old output\n0\n1 1 1\n", encoding="ascii")
    source_gro = tmp_path / "source.gro"
    source_gro.write_text("source\n0\n1 1 1\n", encoding="ascii")
    (formal / "lammps_stage_audit.json").write_text(
        json.dumps(
            {
                "success": True,
                "engine_health": {"passed": True},
                "final_data": str(final_data),
            }
        ),
        encoding="utf-8",
    )
    (stage / "make_dry_precleanup_audit.json").write_text(
        json.dumps(
            {
                "success": True,
                "output_gro": str(output),
                "source_hashes": {
                    "gro_sha256": sha256_file(source_gro),
                    "top_sha256": sha256_file(old_top),
                },
                "run_steps": 200000,
                "target_box_height_nm": None,
            }
        ),
        encoding="utf-8",
    )

    assessment = evaluate_lammps_cleanup_resume(
        stage,
        source_gro=source_gro,
        source_topology=current_top,
        run_steps=200000,
        target_box_height_nm=None,
    )

    assert assessment["status"] == "stale"
    assert assessment["checks"]["source_topology_lammps_semantics"] is False
    assert assessment["checks"]["completed_lammps_bond_graph_identity"] is False
    assert assessment["topology_identity"]["formal_topology_bound_to_audit"] is False
    assert gromacs_bond_graph_identity(current_top)["bond_graph_sha256"] != (
        lammps_data_bond_graph_identity(final_data)["bond_graph_sha256"]
    )


def test_legacy_candidate_requires_matching_producer_bond_graph(
    tmp_path: Path,
) -> None:
    workdir = tmp_path / "workdir"
    repair_dir = workdir / "repair_round"
    repair_dir.mkdir(parents=True)
    candidate = repair_dir / "repaired.gro"
    candidate.write_text("repaired\n0\n1 1 1\n", encoding="ascii")
    topology = workdir / "topol.top"
    _flat_topology(topology, [(1, 2), (2, 3)])
    producer = repair_dir / "soft_min.lammps-data"
    _lammps_data(producer, [(1, 2), (2, 3)])
    cleanup = {
        "pre_em_gro": str(candidate.relative_to(workdir)),
        "pre_em_qc": {"gro": str(candidate.relative_to(workdir))},
    }

    matching = assess_legacy_geometry_candidate_identity(
        workdir, cleanup, topology
    )
    assert matching["accepted"] is True

    _lammps_data(producer, [(1, 3), (2, 3)])
    mismatching = assess_legacy_geometry_candidate_identity(
        workdir, cleanup, topology
    )
    assert mismatching["accepted"] is False
    assert "candidate_current_topology_bond_graph_mismatch" in mismatching[
        "failures"
    ]
