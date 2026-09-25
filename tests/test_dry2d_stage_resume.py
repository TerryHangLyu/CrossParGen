from __future__ import annotations

import json
from pathlib import Path

from crosspargen.dry2d_stage_resume import (
    counterion_covalent_topology_semantic_sha256,
    completed_geometry_checkpoints,
    lammps_topology_semantic_sha256,
    write_geometry_checkpoint,
)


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
