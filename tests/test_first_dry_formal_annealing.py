import hashlib
import json
from pathlib import Path

import pytest

import crosspargen.dry2d_integrated as dry2d
from crosspargen.dry_membrane_uniformity_qc import implementation_provenance
from crosspargen.dry2d_integrated import write_first_relaxation_plan


def test_wall_atomtype_overlay_is_runtime_only_and_idempotent(tmp_path: Path) -> None:
    forcefield = tmp_path / "TEST.ff"
    forcefield.mkdir()
    (forcefield / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\nC C 12.0 0.0 A 0.35 0.28\n", encoding="ascii"
    )
    (forcefield / "forcefield.itp").write_text(
        '#include "ffnonbonded.itp"\n', encoding="ascii"
    )
    (tmp_path / "chain.itp").write_text(
        "[ moleculetype ]\nCHAIN 3\n", encoding="ascii"
    )
    topology = tmp_path / "topol.top"
    topology.write_text(
        '#include "TEST.ff/forcefield.itp"\n#include "chain.itp"\n',
        encoding="ascii",
    )

    first = dry2d._ensure_wall_atomtype_overlay(topology, forcefield)
    second = dry2d._ensure_wall_atomtype_overlay(topology, forcefield)

    assert first["accepted"] is True
    assert first["molecular_atom_assignment_count"] == 0
    assert second["accepted"] is True
    assert topology.read_text(encoding="ascii").count("crosspargen_wall_atomtypes.itp") == 1
    assert "W       W" in (tmp_path / "crosspargen_wall_atomtypes.itp").read_text(
        encoding="ascii"
    )


def test_post_crosslink_formal_annealing_restores_wall_atomtype(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    package = tmp_path / "package"
    source = package / "source"
    forcefield = package / "generated_forcefield" / "TEST.ff"
    source.mkdir(parents=True)
    forcefield.mkdir(parents=True)
    (forcefield / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\nC C 12.0 0.0 A 0.35 0.28\n", encoding="ascii"
    )
    (forcefield / "forcefield.itp").write_text(
        '#include "ffnonbonded.itp"\n', encoding="ascii"
    )
    source_gro = source / "clean.gro"
    source_gro.write_text(
        "clean\n1\n"
        f"{1:5d}{'RES':<5}{'C1':>5}{1:5d}{0.1:8.3f}{0.1:8.3f}{0.1:8.3f}\n"
        "1.00000 1.00000 1.00000\n",
        encoding="ascii",
    )
    source_top = source / "topol.top"
    source_top.write_text(
        '#include "10Q5.ff/forcefield.itp"\n[ system ]\ntest\n',
        encoding="ascii",
    )
    (package / "final_qc.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "final_structure": str(source_gro),
                "final_topology": str(source_top),
            }
        ),
        encoding="utf-8",
    )

    observed: dict[str, object] = {}

    def fake_grompp(workdir: Path, **kwargs: object) -> dict[str, object]:
        observed["include"] = (
            '#include "crosspargen_wall_atomtypes.itp"'
            in (workdir / "topol.top").read_text(encoding="ascii")
        )
        observed["definition"] = "W       W" in (
            workdir / "crosspargen_wall_atomtypes.itp"
        ).read_text(encoding="ascii")
        observed["ntomp"] = kwargs["ntomp"]
        return {"success": False}

    monkeypatch.setattr(dry2d, "_single_forcefield_dir", lambda _: forcefield)
    monkeypatch.setattr(dry2d, "_run_gmx_grompp_mdrun", fake_grompp)

    audit, _ = dry2d.run_formal_post_crosslink_annealing(
        package, system="TEST", execute=True, request_gpu=False, ntomp=12
    )

    assert observed == {"include": True, "definition": True, "ntomp": 12}
    assert audit["wall_atomtype_overlay"]["accepted"] is True
    assert audit["topology_bundle_staging"]["accepted"] is True
    assert (package / "formal_annealing" / "10Q5.ff").exists()
    assert not (package / "formal_annealing" / "10Q5.ff").is_symlink()
    assert (
        package / "formal_annealing" / "10Q5.ff" / "forcefield.itp"
    ).is_file()
    assert audit["gromacs_ntmpi"] == 1
    assert audit["gromacs_ntomp"] == 12


def test_full_execute_command_reuses_completed_formal_annealing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    package = tmp_path / "package"
    source = package / "clean"
    formal = package / "formal_annealing"
    source.mkdir(parents=True)
    formal.mkdir(parents=True)
    source_gro = source / "clean.gro"
    source_top = source / "topol.top"
    source_gro.write_text("clean\n0\n1 1 1\n", encoding="utf-8")
    source_top.write_text("[ system ]\nclean\n", encoding="utf-8")
    final_gro = formal / "formal_post_em_xy_wrapped.gro"
    unwrapped_gro = formal / "formal_post_em.gro"
    final_top = formal / "topol.top"
    scores = formal / "post_annealing_candidate_scores.tsv"
    final_gro.write_text("final\n0\n1 1 1\n", encoding="utf-8")
    unwrapped_gro.write_text("final\n0\n1 1 1\n", encoding="utf-8")
    final_top.write_text("[ system ]\nfinal\n", encoding="utf-8")
    scores.write_text("accepted\ntrue\n", encoding="utf-8")
    (formal / "post_annealing_uniformity_qc_audit.json").write_text(
        json.dumps(
            {
                "accepted": True,
                **implementation_provenance(),
                "input_gro_sha256": hashlib.sha256(
                    unwrapped_gro.read_bytes()
                ).hexdigest(),
                "xlink_summary_sha256": None,
                "output_tsv_sha256": hashlib.sha256(scores.read_bytes()).hexdigest(),
                "crosslinker_resname": "XLK",
                "num_chains": 10,
                "finite_numeric_metrics": True,
            }
        ),
        encoding="utf-8",
    )
    (package / "final_qc.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "final_structure": str(source_gro),
                "final_topology": str(source_top),
            }
        ),
        encoding="utf-8",
    )
    (package / "formal_annealing_audit.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "executed": True,
                "input_structure": str(source_gro),
                "input_topology": str(source_top),
            }
        ),
        encoding="utf-8",
    )
    (package / "post_annealing_dry_qc.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "final_structure": str(final_gro),
                "final_topology": str(final_top),
                "dry_qc_scores": str(scores),
            }
        ),
        encoding="utf-8",
    )
    monkeypatch.setattr(
        dry2d,
        "_run_gmx_grompp_mdrun",
        lambda *_, **__: (_ for _ in ()).throw(
            AssertionError("completed formal annealing must be reused")
        ),
    )

    audit, post_qc = dry2d.run_formal_post_crosslink_annealing(
        package, system="TEST", execute=True
    )

    assert audit["accepted"] is True
    assert audit["reused_existing_completed_stage"] is True
    assert audit["resume_status"] == "migrated_valid"
    assert post_qc["reused_existing_completed_stage"] is True


def test_first_dry_plan_uses_validated_11ns_schedule(tmp_path: Path) -> None:
    audit = write_first_relaxation_plan(tmp_path, execute=False)

    mdp = Path(audit["anneal_mdp"]).read_text(encoding="utf-8")
    assert audit["schedule"]["dt_ps"] == 0.001
    assert audit["schedule"]["nsteps"] == 11000000
    assert audit["schedule"]["total_time_ns"] == 11.0
    assert "nsteps                  = 11000000" in mdp
    assert "annealing-time          = 0 2000 3000 5000 6000 8000 9000 11000" in mdp


def test_first_dry_plan_records_requested_z_wall_planes(tmp_path: Path) -> None:
    audit = write_first_relaxation_plan(
        tmp_path,
        unlinked_audit={"accepted": True, "box_A": [250.0, 240.0, 185.0]},
        execute=False,
    )

    assert audit["boundary_contract"] == {
        "pbc": "xy",
        "box_nm": [25.0, 24.0, 18.5],
        "box_height_nm": 18.5,
        "z_wall_planes_nm": [0.0, 18.5],
        "wall_position_source": "GRO z box boundaries",
        "fixed_z_box_policy_version": "dry2d_fixed_physical_z_v1",
    }


def test_first_dry_plan_reuses_completed_accepted_stage(tmp_path: Path) -> None:
    workdir = tmp_path / "first_dry_relaxation"
    forcefield = tmp_path / "generated_forcefield" / "TEST.ff"
    relaxed = workdir / "first_dry_post_em.gro"
    topology = workdir / "topol.top"
    input_pdb = tmp_path / "uncrosslinked.pdb"
    workdir.mkdir(parents=True)
    forcefield.mkdir(parents=True)
    (forcefield / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\nC C 12.0 0.0 A 0.35 0.28\n", encoding="utf-8"
    )
    (forcefield / "forcefield.itp").write_text(
        '#include "ffnonbonded.itp"\n', encoding="utf-8"
    )
    input_pdb.write_text("END\n", encoding="utf-8")
    relaxed.write_text("relaxed\n0\n1 1 1\n", encoding="utf-8")
    legacy_overlay = workdir / "xpoly_wall_atomtypes.itp"
    legacy_overlay.write_text(
        "[ atomtypes ]\nW W 0.0 0.0 A 0.3190 0.6500\n",
        encoding="utf-8",
    )
    topology.write_text(
        '#include "../generated_forcefield/TEST.ff/forcefield.itp"\n'
        '#include "xpoly_wall_atomtypes.itp"\n[ system ]\ntest\n',
        encoding="utf-8",
    )
    for source, target in (
        (dry2d.MAINLINE_ROOT / "configs" / "first_dry_opt.mdp", workdir / "first_dry_em.mdp"),
        (
            dry2d.MAINLINE_ROOT / "configs" / "first_dry_annealing_11ns.mdp",
            workdir / "first_dry_annealing_11ns.mdp",
        ),
    ):
        target.write_bytes(source.read_bytes())
    existing = {
        "phase": "dry2d_first_dry_relaxation",
        "executed": True,
        "accepted": True,
        "relaxation_level": "gromacs_uncrosslinked_em_formal_11ns_anneal_post_em",
        "relaxed_structure": str(relaxed),
        "relaxed_topology": str(topology),
        "uncrosslinked_input_pdb_sha256": hashlib.sha256(
            input_pdb.read_bytes()
        ).hexdigest(),
        "boundary_contract": {"pbc": "xy", "box_height_nm": 1.0},
        "post_em": {"success": True},
    }
    audit_path = tmp_path / "first_dry_relaxation_audit.json"
    audit_path.write_text(json.dumps(existing), encoding="utf-8")

    audit = write_first_relaxation_plan(
        tmp_path,
        unlinked_audit={
            "accepted": True,
            "pdb": str(input_pdb),
            "box_A": [10.0, 10.0, 10.0],
        },
        execute=True,
        target_box_height_nm=1.0,
    )

    assert audit["accepted"] is True
    assert audit["executed"] is True
    assert audit["reused_existing_completed_stage"] is True
    assert audit["resume_status"] == "migrated_valid"
    assert audit["relaxed_structure"] == (
        "first_dry_relaxation/first_dry_post_em.gro"
    )
    assert audit["relaxed_topology"] == "first_dry_relaxation/topol.top"
    assert not (workdir / "first_dry_annealing_11ns.cpt").exists()
    assert 'crosspargen_wall_atomtypes.itp' in topology.read_text(encoding="utf-8")
    assert 'xpoly_wall_atomtypes.itp' not in topology.read_text(encoding="utf-8")


def test_shared_first_dry_reuse_stages_hash_identical_inputs(tmp_path: Path) -> None:
    source = tmp_path / "source"
    target = tmp_path / "target"
    source_workdir = source / "first_dry_relaxation"
    source_workdir.mkdir(parents=True)
    relaxed = source_workdir / "first_dry_post_em.gro"
    topology = source_workdir / "topol.top"
    relaxed.write_text("relaxed\n0\n1 1 1\n", encoding="utf-8")
    topology.write_text('#include "topol_chain.itp"\n[ system ]\ntest\n', encoding="utf-8")
    support = source_workdir / "topol_chain.itp"
    support.write_text("[ moleculetype ]\nCHAIN 3\n", encoding="utf-8")
    (source / "first_dry_relaxation_audit.json").write_text(
        json.dumps(
            {
                "phase": "dry2d_first_dry_relaxation",
                "executed": True,
                "accepted": True,
                "relaxed_structure": str(relaxed),
                "relaxed_topology": str(topology),
            }
        ),
        encoding="utf-8",
    )

    audit = dry2d.adopt_shared_first_dry_relaxation(source, target)

    assert audit["accepted"] is True
    assert audit["reused_existing_completed_stage"] is True
    assert (target / audit["relaxed_structure"]).read_bytes() == relaxed.read_bytes()
    assert (
        target / "first_dry_relaxation" / "topol_chain.itp"
    ).read_bytes() == support.read_bytes()
    reuse = json.loads((target / "first_dry_reuse_audit.json").read_text())
    assert reuse["source_structure_sha256"] == reuse["target_structure_sha256"]
    assert reuse["source_topology_sha256"] == reuse["target_topology_sha256"]
    assert reuse["topology_bundle"]["accepted"] is True
    assert reuse["topology_bundle"]["portable_without_resolver_roots"] is True


def test_generic_candidate_set_reuses_first_dry_and_stops_after_success(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source_package = tmp_path / "chemistry"
    run_dir = tmp_path / "run"
    source_package.mkdir()
    calls: list[tuple[int, Path, bool | None]] = []
    adoptions: list[tuple[Path, Path]] = []

    def fake_run_one_system(
        system: str,
        *,
        candidate_index: int,
        package_dir_override: Path,
        execute_first_relaxation: bool | None,
        **_: object,
    ) -> dict[str, object]:
        calls.append(
            (candidate_index, package_dir_override, execute_first_relaxation)
        )
        return {
            "system": system,
            "candidate_index": candidate_index,
            "package_dir": str(package_dir_override),
            "accepted": candidate_index == 1,
            "first_dry_relaxation": {"accepted": True},
            "candidate_final_selection": {"accepted": candidate_index == 1},
            "dry_stage_complete": {"accepted": candidate_index == 1},
            "post_annealing_dry_qc": {"accepted": True},
            "remaining_required_gates": [] if candidate_index == 1 else ["uniformity"],
        }

    def fake_adopt(source: Path, target: Path) -> dict[str, object]:
        adoptions.append((source, target))
        return {"accepted": True}

    def fake_select(
        system_dir: Path,
        *,
        system: str,
        candidate_results: list[dict[str, object]],
        min_successful_candidates: int,
    ) -> dict[str, object]:
        assert system_dir == run_dir
        assert system == "TEST"
        assert min_successful_candidates == 1
        assert len(candidate_results) == 2
        return {"accepted": True, "selected_candidate_index": 1}

    monkeypatch.setattr(dry2d, "run_one_system", fake_run_one_system)
    monkeypatch.setattr(dry2d, "adopt_shared_first_dry_relaxation", fake_adopt)
    monkeypatch.setattr(dry2d, "run_candidate_set_selection", fake_select)

    summary = dry2d.run_generic_candidate_set(
        source_package=source_package,
        target_run_dir=run_dir,
        system="TEST",
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_count=5,
        min_successful_candidates=1,
    )

    assert summary["accepted"] is True
    assert summary["candidate_count_attempted"] == 2
    assert summary["stopped_early_after_success"] is True
    assert [item[0] for item in calls] == [0, 1]
    assert calls[0][1] == run_dir / "package"
    assert calls[1][1] == run_dir / "candidates" / "candidate_01" / "package"
    assert calls[1][2] is False
    assert adoptions == [
        (
            run_dir / "package",
            run_dir / "candidates" / "candidate_01" / "package",
        )
    ]


def test_generic_candidate_set_records_one_failure_and_continues(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source_package = tmp_path / "chemistry"
    run_dir = tmp_path / "run"
    source_package.mkdir()
    calls: list[int] = []

    def fake_run_one_system(
        system: str,
        *,
        candidate_index: int,
        package_dir_override: Path,
        **_: object,
    ) -> dict[str, object]:
        calls.append(candidate_index)
        if candidate_index == 0:
            raise RuntimeError("candidate-specific preparation failure")
        return {
            "system": system,
            "candidate_index": candidate_index,
            "package_dir": str(package_dir_override),
            "accepted": True,
            "first_dry_relaxation": {"accepted": True},
            "candidate_final_selection": {"accepted": True},
            "dry_stage_complete": {"accepted": True},
            "post_annealing_dry_qc": {"accepted": True},
            "remaining_required_gates": [],
        }

    def fake_select(
        system_dir: Path,
        *,
        system: str,
        candidate_results: list[dict[str, object]],
        min_successful_candidates: int,
    ) -> dict[str, object]:
        assert system_dir == run_dir
        assert system == "TEST"
        assert min_successful_candidates == 1
        assert candidate_results[0]["accepted"] is False
        assert candidate_results[0]["exception_type"] == "RuntimeError"
        assert candidate_results[1]["accepted"] is True
        return {"accepted": True, "selected_candidate_index": 1}

    monkeypatch.setattr(dry2d, "run_one_system", fake_run_one_system)
    monkeypatch.setattr(dry2d, "run_candidate_set_selection", fake_select)

    summary = dry2d.run_generic_candidate_set(
        source_package=source_package,
        target_run_dir=run_dir,
        system="TEST",
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        candidate_count=2,
        min_successful_candidates=1,
    )

    assert summary["accepted"] is True
    assert calls == [0, 1]
    failure = json.loads(
        (run_dir / "package" / "candidate_failure_audit.json").read_text()
    )
    assert failure["error"] == "candidate-specific preparation failure"


def test_generic_candidate_set_reuses_terminal_candidate_audit(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source_package = tmp_path / "chemistry"
    run_dir = tmp_path / "run"
    package = run_dir / "package"
    source_package.mkdir()
    package.mkdir(parents=True)
    completed = {
        "system": "TEST",
        "candidate_index": 0,
        "package_dir": str(package),
        "chains": 10,
        "cus_per_chain": 150,
        "crosslinks": 120,
        "target_system": {"box_height_nm": 12.0},
        "initial_packing_policy_version": dry2d.INITIAL_PACKING_POLICY_VERSION,
        "lammps_wall_model_version": dry2d.DRY2D_LAMMPS_WALL_MODEL_VERSION,
        "accepted": False,
        "first_dry_relaxation": {"accepted": True},
        "candidate_final_selection": {
            "executed": True,
            "accepted": False,
            "uniformity_gate_policy_version": (
                dry2d.UNIFORMITY_GATE_POLICY_VERSION
            ),
        },
        "dry_stage_complete": {"accepted": False},
        "post_annealing_dry_qc": {"accepted": True},
        "remaining_required_gates": ["uniformity"],
    }
    (package / "dry2d_completion_audit.json").write_text(
        json.dumps(completed), encoding="utf-8"
    )

    def must_not_run(*args: object, **kwargs: object) -> dict[str, object]:
        raise AssertionError("a terminal candidate must be reused")

    def fake_select(
        system_dir: Path,
        *,
        system: str,
        candidate_results: list[dict[str, object]],
        min_successful_candidates: int,
    ) -> dict[str, object]:
        assert candidate_results == [completed]
        return {"accepted": False}

    monkeypatch.setattr(dry2d, "run_one_system", must_not_run)
    monkeypatch.setattr(dry2d, "run_candidate_set_selection", fake_select)

    summary = dry2d.run_generic_candidate_set(
        source_package=source_package,
        target_run_dir=run_dir,
        system="TEST",
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        box_height_nm=12.0,
        candidate_count=1,
        min_successful_candidates=1,
    )

    assert summary["accepted"] is False
    assert summary["candidate_count_attempted"] == 1


def test_single_candidate_entry_reuses_terminal_completion(tmp_path: Path) -> None:
    package = tmp_path / "run" / "package"
    package.mkdir(parents=True)
    selected = package / "make_membrane_crosslinked"
    selected.mkdir()
    (selected / "topol.top").write_text(
        "[ system ]\nportable completed candidate\n", encoding="ascii"
    )
    completed = {
        "system": "TEST",
        "candidate_index": 0,
        "chains": 6,
        "cus_per_chain": 150,
        "crosslinks": 72,
        "target_system": {"box_height_nm": 6.0},
        "initial_packing_policy_version": dry2d.INITIAL_PACKING_POLICY_VERSION,
        "lammps_wall_model_version": dry2d.DRY2D_LAMMPS_WALL_MODEL_VERSION,
        "accepted": True,
        "candidate_final_selection": {
            "executed": True,
            "accepted": True,
            "uniformity_report_only": True,
        },
        "effective_final_post_annealing_qc": {
            "uniformity_qc": {
                "implementation_version": (
                    dry2d.UNIFORMITY_QC_IMPLEMENTATION_VERSION
                )
            }
        },
        "remaining_required_gates": [],
    }
    (package / "dry2d_completion_audit.json").write_text(
        json.dumps(completed), encoding="utf-8"
    )

    result = dry2d.run_one_system(
        "TEST",
        source_package=tmp_path / "missing-source",
        package_dir_override=package,
        target_run_dir=package.parent,
        chains=6,
        cus_per_chain=150,
        crosslinks=72,
        box_height_nm=6.0,
        candidate_index=0,
        uniformity_report_only=True,
        gromacs_ntomp=1,
        lammps_ranks=1,
    )

    assert result == completed


def test_terminal_completion_with_legacy_wall_model_is_not_reused(
    tmp_path: Path,
) -> None:
    completion_path = tmp_path / "dry2d_completion_audit.json"
    completion_path.write_text(
        json.dumps(
            {
                "system": "TEST",
                "candidate_index": 0,
                "chains": 6,
                "cus_per_chain": 150,
                "crosslinks": 72,
                "target_system": {"box_height_nm": 6.0},
                "initial_packing_policy_version": (
                    dry2d.INITIAL_PACKING_POLICY_VERSION
                ),
                "candidate_final_selection": {"executed": True},
            }
        ),
        encoding="utf-8",
    )

    reused = dry2d._reuse_completed_candidate(
        completion_path,
        system="TEST",
        candidate_index=0,
        chains=6,
        cus_per_chain=150,
        crosslinks=72,
        box_height_nm=6.0,
        box_nm=None,
        uniformity_report_only=False,
    )

    assert reused is None


def test_ligpargen_full_staging_copies_resp_model_provenance(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source = tmp_path / "source"
    target = tmp_path / "target"
    source.mkdir()
    (source / "normalized_chemical_input.json").write_text(
        json.dumps({"force_field_backend": "ligpargen-full"}),
        encoding="utf-8",
    )
    monkeypatch.setattr(
        dry2d, "REQUIRED_ROOT_FILES", ("normalized_chemical_input.json",)
    )
    monkeypatch.setattr(dry2d, "OPTIONAL_ROOT_FILES", ())
    monkeypatch.setattr(dry2d, "OPTIONAL_DIRS", ())
    for name in (
        "cru_neighborhood_typing",
        "cu_state_resp_models",
        "ligpargen_full",
    ):
        (source / name).mkdir()
    forcefield = source / "generated_forcefield" / "TEST.ff"
    forcefield.mkdir(parents=True)
    provenance = source / "cu_state_resp_models" / "model_atom_provenance.csv"
    provenance.write_text("atom_id\nA1\n", encoding="utf-8")

    audit = dry2d._copy_required_package(source, target, system="TEST")

    assert audit["accepted"] is True
    assert (
        target / "cu_state_resp_models" / "model_atom_provenance.csv"
    ).read_text(encoding="utf-8") == "atom_id\nA1\n"


def test_staging_copies_only_portable_optimized_resp_geometry(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    source = tmp_path / "source"
    target = tmp_path / "target"
    source.mkdir()
    (source / "normalized_chemical_input.json").write_text(
        json.dumps({"force_field_backend": "ligpargen-full"}),
        encoding="utf-8",
    )
    monkeypatch.setattr(
        dry2d, "REQUIRED_ROOT_FILES", ("normalized_chemical_input.json",)
    )
    monkeypatch.setattr(dry2d, "OPTIONAL_ROOT_FILES", ())
    monkeypatch.setattr(dry2d, "OPTIONAL_DIRS", ())
    for name in (
        "cru_neighborhood_typing",
        "cu_state_resp_models",
        "ligpargen_full",
    ):
        (source / name).mkdir()
    (source / "generated_forcefield" / "TEST.ff").mkdir(parents=True)

    source_model = source / "cu_state_qm" / "cu_state_001_resp"
    source_geometry = source_model / "gpu4pyscf" / "optimized.xyz"
    source_geometry.parent.mkdir(parents=True)
    source_geometry.write_text("1\noptimized\nH 0 0 0\n", encoding="utf-8")
    (source_model / "model_execution_audit.json").write_text(
        json.dumps(
            {
                "backend": "GPU4PySCF",
                "optimized_geometry": str(source_geometry.resolve()),
            }
        ),
        encoding="utf-8",
    )

    audit = dry2d._copy_required_package(source, target, system="TEST")

    target_model = target / "cu_state_qm" / "cu_state_001_resp"
    assert (target_model / "optimized.xyz").read_text(encoding="utf-8") == (
        "1\noptimized\nH 0 0 0\n"
    )
    portable_audit = json.loads(
        (target_model / "model_execution_audit.json").read_text(encoding="utf-8")
    )
    assert portable_audit["optimized_geometry"] == "optimized.xyz"
    assert audit["optimized_resp_geometries"] == [
        {
            "model_id": "cu_state_001_resp",
            "source_audit": str(source_model / "model_execution_audit.json"),
            "recorded_geometry": str(source_geometry.resolve()),
            "copied": True,
            "source_geometry": str(source_geometry.resolve()),
            "target_geometry": str(target_model / "optimized.xyz"),
            "target_audit": str(target_model / "model_execution_audit.json"),
            "sha256": dry2d._sha256(target_model / "optimized.xyz"),
        }
    ]


def test_candidate_set_selection_records_missing_scores_without_crashing(
    tmp_path: Path,
) -> None:
    package = tmp_path / "candidate" / "package"
    package.mkdir(parents=True)
    result = {
        "package_dir": str(package),
        "candidate_index": 0,
        "accepted": False,
        "candidate_final_selection": {},
        "dry_stage_complete": {},
        "post_annealing_dry_qc": {},
        "remaining_required_gates": ["pre_crosslink_source_cleanup"],
    }

    audit = dry2d.run_candidate_set_selection(
        tmp_path / "selection",
        system="TEST",
        candidate_results=[result],
        min_successful_candidates=1,
    )

    assert audit["accepted"] is False
    rows = dry2d.read_csv_rows(
        tmp_path / "selection" / "candidate_set_hard_gate_scores.csv"
    )
    assert rows[0]["hard_gate_scores_present"] == "False"
    assert rows[0]["remaining_required_gates"] == "pre_crosslink_source_cleanup"


def test_first_dry_relaxation_accepts_package_without_effective_torsion_spec(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    forcefield = tmp_path / "generated_forcefield" / "test.ff"
    forcefield.mkdir(parents=True)
    (forcefield / "ffnonbonded.itp").write_text(
        "[ atomtypes ]\nC C 12.0 0.0 A 0.35 0.28\n", encoding="utf-8"
    )
    (forcefield / "forcefield.itp").write_text(
        '#include "ffnonbonded.itp"\n', encoding="utf-8"
    )
    input_pdb = tmp_path / "uncrosslinked.pdb"
    input_pdb.write_text("END\n", encoding="utf-8")

    def fake_run_logged(
        command: list[str],
        workdir: Path,
        log_path: Path,
        **_: object,
    ) -> int:
        log_path.write_text("completed\n", encoding="utf-8")
        if "pdb2gmx" in command:
            (workdir / "topol.top").write_text(
                '#include "../generated_forcefield/test.ff/forcefield.itp"\n'
                "[ system ]\ntest\n",
                encoding="utf-8",
            )
            (workdir / "uncrosslinked_pdb2gmx.gro").write_text(
                "test\n0\n1 1 1\n", encoding="utf-8"
            )
        return 0

    calls: list[str] = []

    def fake_em(*_: object, deffnm: str, **__: object) -> dict[str, object]:
        calls.append(deffnm)
        return {"success": True, "maximum_force": 0.0}

    monkeypatch.setattr(dry2d, "_run_logged", fake_run_logged)
    monkeypatch.setattr(dry2d, "_run_gmx_grompp_mdrun", fake_em)
    monkeypatch.setattr(
        dry2d,
        "_run_formal_annealing_segmented",
        lambda *_, **__: {"success": True},
    )

    audit = write_first_relaxation_plan(
        tmp_path,
        unlinked_audit={
            "accepted": True,
            "pdb": str(input_pdb),
            "box_A": [10.0, 10.0, 10.0],
        },
        execute=True,
        request_gpu=False,
    )

    installation = audit["effective_central_bond_parameter_installation"]
    assert installation["accepted"] is True
    assert installation["applied"] is False
    assert installation["reason"] == "package_has_no_effective_central_bond_parameter_spec"
    assert calls == ["first_dry_em", "first_dry_post_em"]
    assert audit["accepted"] is True


def test_segmented_annealing_resume_preserves_audit_and_numbering(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    mdp = tmp_path / "anneal.mdp"
    mdp.write_text("integrator = md\ndt = 0.001\nnsteps = 10000\n", encoding="utf-8")
    (tmp_path / "conf.gro").write_text("test\n0\n1 1 1\n", encoding="utf-8")
    (tmp_path / "topol.top").write_text("[ system ]\ntest\n", encoding="utf-8")
    (tmp_path / "anneal.cpt").write_text("checkpoint", encoding="utf-8")
    digest = hashlib.sha256(mdp.read_bytes()).hexdigest()
    (tmp_path / "anneal_mdp.sha256").write_text(digest + "\n", encoding="utf-8")
    (tmp_path / "anneal_restart_provenance.json").write_text(
        json.dumps(
            {
                "mdp": "/copied/run/anneal.mdp",
                "mdp_sha256": digest,
                "coordinates": "/copied/run/conf.gro",
                "coordinates_sha256": hashlib.sha256(
                    (tmp_path / "conf.gro").read_bytes()
                ).hexdigest(),
                "topology": "/copied/run/topol.top",
                "topology_sha256": hashlib.sha256(
                    (tmp_path / "topol.top").read_bytes()
                ).hexdigest(),
            }
        ),
        encoding="utf-8",
    )
    audit_path = tmp_path / "anneal_segmented_audit.json"
    audit_path.write_text(
        json.dumps(
            {
                "segments": [
                    {"segment": 1, "command": ["gmx", "mdrun"], "returncode": 0},
                    {"segment": 2, "command": ["gmx", "mdrun"], "returncode": 0},
                ]
            }
        ),
        encoding="utf-8",
    )

    def fake_run_logged(
        command: list[str],
        workdir: Path,
        log_path: Path,
        **_: object,
    ) -> int:
        log_path.write_text("completed\n", encoding="utf-8")
        if "mdrun" in command:
            (workdir / "anneal.gro").write_text("test\n0\n1 1 1\n", encoding="utf-8")
        return 0

    monkeypatch.setattr(dry2d, "_run_logged", fake_run_logged)
    monkeypatch.setattr(dry2d, "_gmx_checkpoint_time_ps", lambda *_: 2.0)
    result = dry2d._run_formal_annealing_segmented(
        tmp_path,
        gmx_executable="gmx",
        mdp="anneal.mdp",
        coordinates="conf.gro",
        topology="topol.top",
        deffnm="anneal",
        ntomp=8,
        request_gpu=False,
    )

    records = json.loads(audit_path.read_text(encoding="utf-8"))["segments"]
    assert [record["segment"] for record in records] == [1, 2, 3]
    assert records[-1]["stdout_log"].endswith("anneal_segment0003_mdrun.stdout")
    assert result["resumed_existing_segment_record_count"] == 2
    assert result["restart_provenance_matches_existing"] is True
    assert result["success"]


def test_segmented_annealing_rejects_checkpoint_from_different_coordinates(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    mdp = tmp_path / "anneal.mdp"
    coordinates = tmp_path / "conf.gro"
    topology = tmp_path / "topol.top"
    mdp.write_text("integrator = md\ndt = 0.001\nnsteps = 10000\n", encoding="utf-8")
    coordinates.write_text("new coordinates\n0\n1 1 1\n", encoding="utf-8")
    topology.write_text("[ system ]\ntest\n", encoding="utf-8")
    (tmp_path / "anneal.cpt").write_text("old checkpoint", encoding="utf-8")
    (tmp_path / "anneal.gro").write_text("old terminal coordinates", encoding="utf-8")
    (tmp_path / "anneal_restart_provenance.json").write_text(
        json.dumps(
            {
                "mdp": str(mdp),
                "mdp_sha256": hashlib.sha256(mdp.read_bytes()).hexdigest(),
                "coordinates": str(coordinates),
                "coordinates_sha256": "sha256-of-different-coordinates",
                "topology": str(topology),
                "topology_sha256": hashlib.sha256(topology.read_bytes()).hexdigest(),
            }
        ),
        encoding="utf-8",
    )

    def fake_run_logged(
        command: list[str],
        workdir: Path,
        log_path: Path,
        **_: object,
    ) -> int:
        log_path.write_text("completed\n", encoding="utf-8")
        if "mdrun" in command:
            (workdir / "anneal.gro").write_text("new terminal coordinates", encoding="utf-8")
        return 0

    monkeypatch.setattr(dry2d, "_run_logged", fake_run_logged)
    monkeypatch.setattr(dry2d, "_gmx_checkpoint_time_ps", lambda *_: 0.0)
    result = dry2d._run_formal_annealing_segmented(
        tmp_path,
        gmx_executable="gmx",
        mdp="anneal.mdp",
        coordinates="conf.gro",
        topology="topol.top",
        deffnm="anneal",
        ntomp=8,
        request_gpu=False,
    )

    stale = json.loads(
        (tmp_path / "anneal_stale_checkpoint_audit.json").read_text(encoding="utf-8")
    )
    assert stale["reason"] == "annealing_restart_provenance_changed"
    assert any("anneal.cpt.stale_provenance" in path for path in stale["archived_files"])
    assert any("anneal.gro.stale_provenance" in path for path in stale["archived_files"])
    assert result["restart_provenance_matches_existing"] is False
    assert result["resumed_existing_segment_record_count"] == 0


def test_segmented_new_phase_does_not_add_input_checkpoint_time_to_target(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    (tmp_path / "phase.mdp").write_text(
        "integrator = md\ndt = 0.001\nnsteps = 2000000\n",
        encoding="utf-8",
    )
    (tmp_path / "input.gro").write_text("test\n0\n1 1 1\n", encoding="utf-8")
    (tmp_path / "input.cpt").write_text("old phase checkpoint", encoding="utf-8")
    (tmp_path / "topol.top").write_text("[ system ]\ntest\n", encoding="utf-8")

    checkpoint_times = {
        "input.cpt": 11000.0,
        "phase.cpt": 2000.0,
    }

    def fake_checkpoint_time(_: str, checkpoint: Path, __: Path) -> float | None:
        return checkpoint_times.get(checkpoint.name)

    def fake_run_logged(
        command: list[str],
        workdir: Path,
        log_path: Path,
        **_: object,
    ) -> int:
        log_path.write_text("completed\n", encoding="utf-8")
        if "grompp" in command:
            (workdir / "phase.tpr").write_text("tpr", encoding="utf-8")
        return 0

    def fake_checkpoint_to_gro(
        _: str,
        workdir: Path,
        *,
        deffnm: str,
        output_gro: str,
    ) -> dict[str, object]:
        output = workdir / output_gro
        output.write_text("final\n0\n1 1 1\n", encoding="utf-8")
        return {
            "returncode": 0,
            "output_exists": True,
            "output_gro": str(output),
            "deffnm": deffnm,
        }

    monkeypatch.setattr(dry2d, "_run_logged", fake_run_logged)
    monkeypatch.setattr(dry2d, "_gmx_checkpoint_time_ps", fake_checkpoint_time)
    monkeypatch.setattr(dry2d, "_checkpoint_to_gro", fake_checkpoint_to_gro)

    # Emulate an interrupted invocation whose new phase already reached 2 ns.
    (tmp_path / "phase.cpt").write_text("new phase checkpoint", encoding="utf-8")
    coordinate_hash = hashlib.sha256((tmp_path / "input.gro").read_bytes()).hexdigest()
    topology_hash = hashlib.sha256((tmp_path / "topol.top").read_bytes()).hexdigest()
    mdp_hash = hashlib.sha256((tmp_path / "phase.mdp").read_bytes()).hexdigest()
    state_hash = hashlib.sha256((tmp_path / "input.cpt").read_bytes()).hexdigest()
    (tmp_path / "phase_restart_provenance.json").write_text(
        json.dumps(
            {
                "mdp_sha256": mdp_hash,
                "coordinates_sha256": coordinate_hash,
                "topology_sha256": topology_hash,
                "state_checkpoint_sha256": state_hash,
            }
        ),
        encoding="utf-8",
    )

    result = dry2d._run_formal_annealing_segmented(
        tmp_path,
        gmx_executable="gmx",
        mdp="phase.mdp",
        coordinates="input.gro",
        topology="topol.top",
        deffnm="phase",
        ntomp=8,
        request_gpu=False,
        state_checkpoint="input.cpt",
    )

    assert result["input_checkpoint_time_ps"] == 11000.0
    assert result["phase_duration_ps"] == 2000.0
    assert result["target_time_ps"] == 2000.0
    assert result["target_reached"] is True
    assert result["success"] is True


def test_converged_em_backup_can_be_reused_after_interrupted_rerun(
    tmp_path: Path,
) -> None:
    gro = tmp_path / "first_dry_em.gro"
    gro.write_text("converged\n0\n1 1 1\n", encoding="utf-8")
    backup_log = tmp_path / "#first_dry_em.log.1#"
    backup_log.write_text(
        "Steepest Descents converged to Fmax < 500 in 100 steps\n"
        "Maximum force = 4.9000000e+02\n",
        encoding="utf-8",
    )
    interrupted_log = tmp_path / "first_dry_em.log"
    interrupted_log.write_text("Step= 10 Fmax= 2.0e+04\n", encoding="utf-8")

    evidence = dry2d._reuse_converged_em_output(
        tmp_path,
        deffnm="first_dry_em",
    )
    assert evidence is not None
    assert evidence["success"]
    assert evidence["reused_existing_completed_stage"]
    assert evidence["maximum_force"] == 490.0
    assert evidence["log"] == str(backup_log)
