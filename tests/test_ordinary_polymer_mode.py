from __future__ import annotations

import csv
import json
from argparse import Namespace
from pathlib import Path

import pytest

from crosspargen import cli
import crosspargen.dry2d_integrated as dry2d
import crosspargen.final_membrane_annealing as final_annealing
from crosspargen.copolymer_input import write_copolymer_input_package
from crosspargen.cu_state_forcefield import (
    _is_next_cu_boundary,
    _is_previous_cu_boundary,
)
from crosspargen.cu_state_typing import write_cu_state_typing_contexts
from crosspargen.dry2d_integrated import _complete_ordinary_dry2d


def test_cli_accepts_ordinary_polymer_without_crosslink_arguments() -> None:
    args = cli.build_parser().parse_args(
        [
            "copolymer-input",
            "--name",
            "PE",
            "--CRU",
            "[*]CC[*]",
            "--CU-charge",
            "0",
            "--out-dir",
            "runs/pe",
        ]
    )

    assert args.branching_residue is None
    assert args.branching_index is None
    assert args.crosslinker is None


def test_ordinary_input_writes_only_start_normal_end_states(tmp_path: Path) -> None:
    summary = write_copolymer_input_package(
        tmp_path,
        name="PE",
        cru=["[*]CC[*]"],
        cu_charge=[0],
        resp_cap=["[C[*]]"],
    )

    normalized = json.loads((tmp_path / "normalized_chemical_input.json").read_text())
    states = json.loads((tmp_path / "residue_state_plan.json").read_text())
    resp = json.loads((tmp_path / "cu_state_resp_model_plan.json").read_text())

    assert summary["passed"] is True
    assert summary["polymer_mode"] == "ordinary_polymer"
    assert normalized["branching_indices"] == []
    assert normalized["branching_residue"] is None
    assert normalized["crosslinker"] is None
    assert [row["role"] for row in states["residue_states"]] == [
        "starting",
        "normal",
        "ending",
    ]
    assert [row["state_type"] for row in resp["models"]] == [
        "starting",
        "ordinary",
        "ending",
    ]

    typing = write_cu_state_typing_contexts(tmp_path)
    assert typing["accepted"] is True
    assert typing["branch_models"] == []


def test_pvp_lactam_typing_keeps_amide_and_ring_n_contexts_distinct(
    tmp_path: Path,
) -> None:
    pytest.importorskip("foyer")
    write_copolymer_input_package(
        tmp_path,
        name="PVP",
        cru=["[*]C(N1C(=O)CCC1)C[*]"],
        cu_charge=[0],
        resp_cap=["[C[*]]"],
    )

    typing = write_cu_state_typing_contexts(tmp_path, run_foyer=True)
    rows = list(
        csv.DictReader(
            (tmp_path / "cu_state_projected_atom_types.csv").open(
                encoding="utf-8", newline=""
            )
        )
    )
    # Element-specific polymer ports reserve the backbone atoms as CPL/CPR.
    # The carbon in the lactam ring adjacent to N is therefore C04; C05 was
    # its legacy name before port atoms received stable names.
    lactam_adjacent = [row for row in rows if row["rtp_atom_name"] == "C04"]
    backbone_n_adjacent = {
        row["target_state"]: row["atom_type"]
        for row in rows
        if row["rtp_atom_name"] == "CPL"
    }

    assert typing["accepted"] is True
    assert len(lactam_adjacent) == 3
    assert {row["atom_type"] for row in lactam_adjacent} == {"opls_245"}
    assert backbone_n_adjacent == {
        "CU0_START": "opls_245",
        "CU0_NORMAL": "opls_246",
        "CU0_END": "opls_246",
    }


def test_ordinary_input_records_single_chain_target(tmp_path: Path) -> None:
    summary = write_copolymer_input_package(
        tmp_path,
        name="PE",
        cru=["[*]CC[*]"],
        cu_charge=[0],
        cus_per_chain=150,
    )

    normalized = json.loads((tmp_path / "normalized_chemical_input.json").read_text())
    assert normalized["ordinary_chain_target"] == {
        "chains": 1,
        "cus_per_chain": 150,
        "crosslinks": 0,
        "box_height_nm": 12.0,
    }
    assert summary["ordinary_chain_target"] == normalized["ordinary_chain_target"]
    assert normalized["system_scale"] == normalized["ordinary_chain_target"]
    assert json.loads((tmp_path / "target_system.json").read_text())[
        "geometry_mode"
    ] == "dry_2d_uncrosslinked_membrane"


@pytest.mark.parametrize(
    "kwargs",
    [
        {"branching_residue": "[*:1]C([*:3])C[*:2]"},
        {
            "branching_residue": "[*:1]C([*:3])C[*:2]",
            "branching_index": [0],
        },
        {"crosslinker": "[*]CC[*]"},
    ],
)
def test_partial_crosslink_chemistry_is_rejected(
    tmp_path: Path, kwargs: dict[str, object]
) -> None:
    with pytest.raises(ValueError, match="must be supplied together"):
        write_copolymer_input_package(
            tmp_path,
            name="PE",
            cru=["[*]CC[*]"],
            cu_charge=[0],
            **kwargs,
        )


def test_auto_dry2d_ordinary_mode_requires_chain_length(capsys, tmp_path: Path) -> None:
    args = cli.build_parser().parse_args(
        [
            "copolymer-input",
            "--name",
            "PE",
            "--CRU",
            "[*]CC[*]",
            "--CU-charge",
            "0",
            "--auto-dry2d",
            "--out-dir",
            str(tmp_path),
        ]
    )

    assert args.func(args) == 2
    assert "requires --cus-per-chain" in capsys.readouterr().err


def test_auto_dry2d_routes_ordinary_polymer_to_first_dry_only(
    monkeypatch, tmp_path: Path
) -> None:
    package_dir = tmp_path / "package"
    captured: dict[str, object] = {}

    def fake_input(out_dir: Path, **_kwargs):
        out_dir.mkdir(parents=True)
        return {"passed": True, "out_dir": str(out_dir)}

    def fake_pipeline(out_dir: Path, _args):
        return {
            "success": True,
            "status": "complete",
            "forcefield_dir": str(out_dir / "generated_forcefield/pe.ff"),
            "stages": [],
        }

    def fake_dry2d(args):
        captured["args"] = args
        return 0

    monkeypatch.setattr(cli, "write_copolymer_input_package", fake_input)
    monkeypatch.setattr(cli, "_run_copolymer_input_auto_resp", fake_pipeline)
    monkeypatch.setattr(cli, "cmd_dry2d_build", fake_dry2d)
    args = cli.build_parser().parse_args(
        [
            "copolymer-input",
            "--name",
            "PE",
            "--CRU",
            "[*]CC[*]",
            "--CU-charge",
            "0",
            "--chains",
            "10",
            "--cus-per-chain",
            "150",
            "--crosslinks",
            "0",
            "--auto-dry2d",
            "--out-dir",
            str(package_dir),
        ]
    )

    assert args.func(args) == 0
    dry2d_args = captured["args"]
    assert dry2d_args.candidate_count == 1
    assert dry2d_args.execute_topology is False
    assert dry2d_args.execute_cleanup is True
    assert dry2d_args.execute_formal_annealing is False
    assert dry2d_args.anneal_until_energy_saturated is True


def test_ordinary_dry_completion_skips_every_crosslink_stage(tmp_path: Path) -> None:
    workdir = tmp_path / "first_dry_relaxation"
    workdir.mkdir()
    structure = workdir / "first_dry_post_em.gro"
    topology = workdir / "topol.top"
    structure.write_text("ordinary\n0\n1 1 1\n", encoding="utf-8")
    topology.write_text("[ system ]\nordinary\n", encoding="utf-8")

    completion = _complete_ordinary_dry2d(
        tmp_path,
        system="PE",
        source_package=tmp_path,
        target_payload={"crosslinks": 0},
        target_stage_audits={},
        runtime_tools={"accepted": True},
        reuse={"accepted": True},
        bonded_coverage_gate={"accepted": True},
        unlinked={"accepted": True},
        first_relax={
            "accepted": True,
            "relaxed_structure": str(structure),
            "relaxed_topology": str(topology),
        },
        source_cleanup={
            "accepted": True,
            "final_structure": str(structure),
            "final_topology": str(topology),
        },
        final_annealing={"accepted": False, "executed": False},
        final_annealing_required=False,
        chains=10,
        cus_per_chain=150,
        requested_crosslink_stages={"execute_cleanup": True},
    )

    assert completion["accepted"] is True
    assert completion["crosslinks"] == 0
    assert all(
        row["status"] == "not_applicable"
        for row in completion["skipped_crosslink_stages"].values()
    )
    target = tmp_path / "make_membrane_uncrosslinked"
    assert (target / "selected_dry_uncrosslinked_membrane.gro").is_file()
    assert not (tmp_path / "make_membrane_crosslinked").exists()


@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_ordinary_dry_runner_returns_before_selector_and_cleanup(
    monkeypatch, tmp_path: Path
) -> None:
    source = tmp_path / "source"
    package = tmp_path / "run" / "package"
    source.mkdir()

    def fake_copy(_source: Path, target: Path, **_kwargs):
        target.mkdir(parents=True)
        (target / "normalized_chemical_input.json").write_text(
            json.dumps(
                {
                    "polymer_mode": "ordinary_polymer",
                    "ordered_CU": [{"normalized": "[*:1]CC[*:2]"}],
                    "branching_indices": [],
                    "branching_residue": None,
                    "crosslinker": None,
                    "charge_constraints": {
                        "CU_charge": [0],
                        "crosslinked_product_target_charge": None,
                    },
                }
            ),
            encoding="utf-8",
        )
        (target / "chemical_input_audit.json").write_text(
            json.dumps({"name": "PE"}), encoding="utf-8"
        )
        return {"accepted": True}

    monkeypatch.setattr(dry2d, "_copy_required_package", fake_copy)
    monkeypatch.setattr(
        dry2d,
        "resolve_md_runtime",
        lambda **_kwargs: {
            "tools": {
                "gmx": {
                    "available": True,
                    "executable": "gmx",
                    "within_managed_environment": True,
                },
                "lammps": {
                    "available": True,
                    "executable": "lmp",
                    "within_managed_environment": False,
                },
                "mpiexec": {
                    "available": True,
                    "executable": "mpiexec",
                    "within_managed_environment": False,
                },
            },
            "lammps_mpiexec_same_prefix": True,
        },
    )
    monkeypatch.setattr(
        dry2d,
        "audit_target_system_stage",
        lambda *_args, **_kwargs: {"accepted": True},
    )
    monkeypatch.setattr(
        dry2d,
        "run_dry2d_bonded_coverage_gate",
        lambda *_args, **_kwargs: {"accepted": True},
    )
    monkeypatch.setattr(
        dry2d,
        "build_uncrosslinked_dry_membrane",
        lambda *_args, **_kwargs: {"accepted": True},
    )

    def fake_first_relax(target: Path, **kwargs):
        assert kwargs["execute"] is True
        assert kwargs["ntomp"] == 12
        assert kwargs["lammps_ranks"] == 12
        assert kwargs["cleanup_jobs"] == 12
        assert kwargs["initial_cleanup_contract"].profile.value == "initial_packed_source"
        assert kwargs["initial_cleanup_contract"].expected_component_count == 10
        workdir = target / "first_dry_relaxation"
        workdir.mkdir()
        structure = workdir / "first_dry_post_em.gro"
        topology = workdir / "topol.top"
        structure.write_text("ordinary\n0\n1 1 1\n", encoding="utf-8")
        topology.write_text("[ system ]\nordinary\n", encoding="utf-8")
        return {
            "accepted": True,
            "relaxed_structure": str(structure),
            "relaxed_topology": str(topology),
        }

    monkeypatch.setattr(dry2d, "write_first_relaxation_plan", fake_first_relax)
    monkeypatch.setattr(
        dry2d,
        "probe_lammps_acceleration",
        lambda *_args, **_kwargs: {"available": True},
    )
    def fake_acceleration(*_args, **kwargs):
        assert kwargs["cpu_ranks"] == 12
        return {"accepted": True, "selected": "cpu"}

    monkeypatch.setattr(dry2d, "select_lammps_acceleration", fake_acceleration)

    def fake_cleanup(_target, **kwargs):
        assert kwargs["ntomp"] == 12
        assert kwargs["lammps_ranks"] == 12
        assert kwargs["jobs"] == 12
        return {
            "accepted": True,
            "final_structure": str(kwargs["source_gro"]),
            "final_topology": str(kwargs["source_topology"]),
        }

    monkeypatch.setattr(dry2d, "run_cleanup_profile", fake_cleanup)
    def fake_final_annealing(_target, **kwargs):
        assert kwargs["options"]["ntomp"] == 12
        return {
            "accepted": True,
            "final_structure": str(
                package / "first_dry_relaxation" / "first_dry_post_em.gro"
            ),
            "final_topology": str(
                package / "first_dry_relaxation" / "topol.top"
            ),
        }

    monkeypatch.setattr(
        final_annealing,
        "run_non_crosslinked_final_annealing",
        fake_final_annealing,
    )

    def forbidden(*_args, **_kwargs):
        raise AssertionError("crosslink-specific stage was called")

    monkeypatch.setattr(dry2d, "write_membrane_plan", forbidden)
    monkeypatch.setattr(dry2d, "build_all_atom_membrane", forbidden)
    monkeypatch.setattr(dry2d, "run_formal_post_crosslink_annealing", forbidden)

    result = dry2d.run_one_system(
        "PE",
        source_package=source,
        package_dir_override=package,
        target_run_dir=package.parent,
        chains=10,
        cus_per_chain=150,
        crosslinks=0,
        execute_topology=True,
        execute_cleanup=True,
        execute_formal_annealing=True,
        anneal_until_energy_saturated=True,
        gromacs_ntomp=12,
        lammps_ranks=12,
    )

    assert result["accepted"] is True
    assert result["polymer_mode"] == "ordinary_polymer"
    assert result["runtime_executables"]["requirements"] == {
        "gmx": True,
        "lammps": True,
        "mpiexec": True,
    }
    assert result["source_cleanup"]["accepted"] is True
    assert result["runtime_resources"]["effective_gromacs_ntomp"] == 12
    assert result["runtime_resources"]["effective_lammps_ranks"] == 12
    assert result["runtime_resources"]["effective_cleanup_jobs"] == 12
    assert result["runtime_resources"]["cleanup_jobs_source"] == (
        "derived_from_validated_build_resources"
    )


def test_auto_resp_materializes_requested_ordinary_chain(
    monkeypatch, tmp_path: Path
) -> None:
    (tmp_path / "normalized_chemical_input.json").write_text(
        json.dumps(
            {
                "polymer_mode": "ordinary_polymer",
                "ordinary_chain_target": {"cus_per_chain": 24},
            }
        )
    )
    (tmp_path / "chemical_input_audit.json").write_text(
        json.dumps({"name": "PE"})
    )

    def fake_typing(package_dir: Path, **_kwargs):
        (package_dir / "cu_state_projected_atom_types_audit.json").write_text(
            json.dumps(
                {
                    "success": True,
                    "projected_atom_count": 6,
                    "missing_atom_type_count": 0,
                }
            )
        )
        return {"accepted": True}

    monkeypatch.setattr(cli, "write_cu_state_typing_contexts", fake_typing)
    monkeypatch.setattr(
        cli,
        "write_cu_state_bonded_coverage",
        lambda *_args, **_kwargs: {
            "accepted": True,
            "unique_requirement_count": 4,
            "unresolved_unique_requirement_count": 0,
        },
    )
    monkeypatch.setattr(
        cli,
        "run_cu_state_resp",
        lambda *_args, **_kwargs: {
            "success": True,
            "production_ready": True,
            "charge_row_count": 6,
            "uncovered_projected_atom_count": 0,
        },
    )
    monkeypatch.setattr(
        cli,
        "write_cu_state_gromacs_package",
        lambda package_dir: {
            "success": True,
            "forcefield_dir": str(package_dir / "generated_forcefield/pe.ff"),
            "missing_atomtype_rows": [],
        },
    )
    captured: dict[str, object] = {}

    def fake_chain(package_dir: Path, **kwargs):
        captured.update(kwargs)
        return {
            "accepted": True,
            "chain_pdb_path": str(package_dir / "uncrosslinked_chain_source/chain.pdb"),
            "chain_audit_path": str(package_dir / "uncrosslinked_chain_source/chain.audit.json"),
        }

    monkeypatch.setattr(cli, "materialize_uncrosslinked_chain_source", fake_chain)
    args = Namespace(
        foyer_python=None,
        foyer_xml=None,
        source_forcefield=None,
        missing_parameter_policy="fail",
        ligpargen_command=None,
        ligpargen_bossdir=None,
        ligpargen_fragment_radius=2,
        ligpargen_max_atoms=200,
        ligpargen_max_contexts=3,
        orca="orca",
        qm_backend="auto",
        qm_python=None,
        xtb=None,
        qm_memory_mb=64000,
        gpu_headroom_mb=512,
        resp_max_parallel=1,
        resp_nprocs=8,
    )

    audit = cli._run_copolymer_input_auto_resp(tmp_path, args)

    assert audit["success"] is True
    assert captured == {"system": "PE", "cus_per_chain": 24}
    assert audit["stages"][-1]["stage"] == "ordinary_polyconf_chain"


def test_cu_boundary_direction_is_independent_of_cru_size() -> None:
    one_cu_current = {"instance_id": "R0_CU0", "residue_index": 1}
    one_cu_next = {"instance_id": "R1_CU0", "residue_index": 2}
    assert _is_next_cu_boundary(one_cu_current, one_cu_next)
    assert _is_previous_cu_boundary(one_cu_next, one_cu_current)

    three_cu_current = {"instance_id": "R0_CU2", "residue_index": 1}
    three_cu_next = {"instance_id": "R1_CU0", "residue_index": 2}
    assert _is_next_cu_boundary(three_cu_current, three_cu_next)
    assert _is_previous_cu_boundary(three_cu_next, three_cu_current)
