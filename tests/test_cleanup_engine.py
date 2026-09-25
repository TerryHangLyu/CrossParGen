from __future__ import annotations

from pathlib import Path

import crosspargen.cleanup_engine as cleanup_engine
from crosspargen.pe_aromatic_cleanup import (
    _legacy_cleanup_topology,
    _reference_cleanup_args,
    _run_bulk3d_soft_npt_after_clean,
)
from crosspargen.cleanup_engine import (
    CleanupContract,
    CleanupProfile,
    run_cleanup_profile,
)


def test_cleanup_stage_label_isolated_and_source_hashed(
    monkeypatch, tmp_path: Path
) -> None:
    source_gro = tmp_path / "source.gro"
    source_top = tmp_path / "source.top"
    source_gro.write_text("source\n0\n1 1 1\n", encoding="ascii")
    source_top.write_text("[ system ]\nsource\n", encoding="ascii")

    def fake_cleanup(audit_dir: Path, **_kwargs):
        workdir = audit_dir / "workdir"
        final = workdir / "final.gro"
        final.write_text("final\n0\n1 1 1\n", encoding="ascii")
        cleanup_engine.write_json(
            audit_dir / "final_qc.json", {"final_structure": str(final)}
        )
        return {"accepted": True}

    monkeypatch.setattr(cleanup_engine, "run_copolymer_cleanup", fake_cleanup)
    monkeypatch.setattr(
        cleanup_engine,
        "audit_network_connectivity",
        lambda *_args, **_kwargs: {"accepted": True},
    )
    contract = CleanupContract(
        profile=CleanupProfile.INITIAL_PACKED_SOURCE,
        expected_component_count=5,
    )
    audit = run_cleanup_profile(
        tmp_path / "package",
        source_gro=source_gro,
        source_topology=source_top,
        system="PVP",
        contract=contract,
        request_gpu=False,
        stage_label="pre_anneal_initial_packed_source",
    )

    assert audit["accepted"] is True
    assert audit["stage_label"] == "pre_anneal_initial_packed_source"
    assert len(audit["source_gro_sha256"]) == 64
    assert len(audit["source_topology_sha256"]) == 64
    assert Path(audit["audit_dir"]).name == "pre_anneal_initial_packed_source"
    boundary = audit["boundary_contract"]
    assert boundary["pbc"] == "xy"
    assert boundary["box_nm"] == [1.0, 1.0, 1.0]
    assert boundary["box_height_nm"] == 1.0
    assert boundary["z_wall_planes_nm"] == [0.0, 1.0]
    assert boundary["fixed_z_box_policy_version"] == "dry2d_fixed_physical_z_v1"
    assert boundary["fixed_height_preserved"] is True
    assert boundary["fixed_z_input"]["per_atom_z_wrapping"] is False


def test_full_execute_command_reuses_accepted_cleanup_profile(
    monkeypatch, tmp_path: Path
) -> None:
    source_gro = tmp_path / "source.gro"
    source_top = tmp_path / "source.top"
    source_gro.write_text("source\n0\n1 1 1\n", encoding="ascii")
    source_top.write_text("[ system ]\nsource\n", encoding="ascii")
    calls = 0

    def fake_cleanup(audit_dir: Path, **_kwargs):
        nonlocal calls
        calls += 1
        workdir = audit_dir / "workdir"
        final = workdir / "final.gro"
        final.write_text("final\n0\n1 1 1\n", encoding="ascii")
        cleanup_engine.write_json(
            audit_dir / "final_qc.json", {"final_structure": str(final)}
        )
        return {"accepted": True}

    monkeypatch.setattr(cleanup_engine, "run_copolymer_cleanup", fake_cleanup)
    monkeypatch.setattr(
        cleanup_engine,
        "audit_network_connectivity",
        lambda *_args, **_kwargs: {"accepted": True},
    )
    contract = CleanupContract(
        profile=CleanupProfile.PRE_CROSSLINK_SOURCE,
        expected_component_count=5,
    )
    package = tmp_path / "package"
    first = run_cleanup_profile(
        package,
        source_gro=source_gro,
        source_topology=source_top,
        system="PVP",
        contract=contract,
        request_gpu=False,
    )
    second = run_cleanup_profile(
        package,
        source_gro=source_gro,
        source_topology=source_top,
        system="PVP",
        contract=contract,
        request_gpu=False,
    )

    assert first["accepted"] is True
    assert second["accepted"] is True
    assert second["reused_existing_completed_stage"] is True
    assert second["resume_status"] == "valid"
    assert calls == 1


def test_legacy_cleanup_audit_migrates_from_staged_topology_semantics(
    monkeypatch, tmp_path: Path
) -> None:
    source_gro = tmp_path / "source.gro"
    source_top = tmp_path / "source.top"
    source_gro.write_text("source\n0\n1 1 1\n", encoding="ascii")
    source_top.write_text("[ system ]\nsource\n", encoding="ascii")
    calls = 0

    def fake_cleanup(audit_dir: Path, **_kwargs):
        nonlocal calls
        calls += 1
        final = audit_dir / "workdir" / "final.gro"
        final.write_text("final\n0\n1 1 1\n", encoding="ascii")
        cleanup_engine.write_json(
            audit_dir / "final_qc.json", {"final_structure": str(final)}
        )
        return {"accepted": True}

    monkeypatch.setattr(cleanup_engine, "run_copolymer_cleanup", fake_cleanup)
    monkeypatch.setattr(
        cleanup_engine,
        "audit_network_connectivity",
        lambda *_args, **_kwargs: {"accepted": True},
    )
    contract = CleanupContract(
        profile=CleanupProfile.PRE_CROSSLINK_SOURCE,
        expected_component_count=5,
    )
    package = tmp_path / "package"
    first = run_cleanup_profile(
        package,
        source_gro=source_gro,
        source_topology=source_top,
        system="PVP",
        contract=contract,
        request_gpu=False,
    )
    audit_path = Path(first["audit_dir"]) / "cleanup_profile_audit.json"
    legacy = cleanup_engine.read_json(audit_path)
    legacy.pop("source_topology_semantic_sha256", None)
    legacy.pop("resume_semantics_version", None)
    cleanup_engine.write_json(audit_path, legacy)

    second = run_cleanup_profile(
        package,
        source_gro=source_gro,
        source_topology=source_top,
        system="PVP",
        contract=contract,
        request_gpu=False,
    )

    assert second["accepted"] is True
    assert second["resume_status"] == "migrated_valid"
    assert second["reused_existing_completed_stage"] is True
    assert calls == 1


def test_cleanup_stage_label_rejects_path_syntax(tmp_path: Path) -> None:
    source_gro = tmp_path / "source.gro"
    source_top = tmp_path / "source.top"
    source_gro.write_text("source\n0\n1 1 1\n", encoding="ascii")
    source_top.write_text("[ system ]\nsource\n", encoding="ascii")
    try:
        run_cleanup_profile(
            tmp_path / "package",
            source_gro=source_gro,
            source_topology=source_top,
            system="PVP",
            contract=CleanupContract(
                profile=CleanupProfile.INITIAL_PACKED_SOURCE,
                expected_component_count=1,
            ),
            stage_label="../escape",
        )
    except ValueError as error:
        assert "Invalid cleanup stage label" in str(error)
    else:
        raise AssertionError("Unsafe cleanup stage label was accepted")


def test_reference_cleanup_uses_validated_small_residual_piercing_limit() -> None:
    args = _reference_cleanup_args(8, 8)

    assert args.soft_guided_piercing_threshold == 15
    assert args.lammps_profile == "nve_limit"
    assert args.lammps_run_steps == 5000
    assert args.lammps_np == 1
    assert args.allow_serial_fallback is False
    assert args.accept_post_em_guided_recovery is False


def test_reference_cleanup_accepts_bulk3d_soft_npt_override() -> None:
    args = _reference_cleanup_args(
        8,
        8,
        pbc_dimensions="xyz",
        lammps_np=8,
        lammps_profile="bulk3d_soft_npt",
        lammps_run_steps=200000,
    )

    assert args.pbc_dimensions == "xyz"
    assert args.with_walls is False
    assert args.lammps_profile == "bulk3d_soft_npt"
    assert args.lammps_run_steps == 200000
    assert args.lammps_np == 8


def test_reference_cleanup_enables_guarded_parallel_bulk3d_soft() -> None:
    args = _reference_cleanup_args(
        8,
        8,
        pbc_dimensions="xyz",
        lammps_np=8,
        allow_serial_fallback=True,
    )

    assert args.lammps_np == 8
    assert args.allow_serial_fallback is True


def test_bulk3d_soft_npt_refuses_unclean_input(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr(
        "crosspargen.pe_aromatic_cleanup._qc",
        lambda *_args, **_kwargs: {
            "accepted_geometry": False,
            "bond": {"fail_count": 1},
            "detect": {"piercing_count": 0},
        },
    )

    gro, qc, audit = _run_bulk3d_soft_npt_after_clean(
        tmp_path,
        "unclean.gro",
        "bulk_npt",
        8,
        8,
    )

    assert gro == "unclean.gro"
    assert qc["accepted_geometry"] is False
    assert audit["executed"] is False
    assert audit["blocker"] == "bulk3d_soft_npt_requires_clean_input_geometry"


def test_legacy_cleanup_topology_is_temporary_and_restored(tmp_path: Path) -> None:
    source = tmp_path / "source.top"
    source.write_text("production\n", encoding="ascii")
    production = tmp_path / "topol.top"
    production.symlink_to(source)
    expanded = tmp_path / "topol_qc_expanded.top"
    expanded.write_text("expanded\n", encoding="ascii")

    with _legacy_cleanup_topology(tmp_path):
        assert production.is_symlink()
        assert production.read_text(encoding="ascii") == "expanded\n"

    assert production.is_symlink()
    assert production.resolve() == source.resolve()
    assert production.read_text(encoding="ascii") == "production\n"


def test_post_crosslink_profile_publishes_legacy_audit_locations(
    monkeypatch, tmp_path: Path
) -> None:
    source_gro = tmp_path / "source.gro"
    source_top = tmp_path / "source.top"
    source_gro.write_text("source\n0\n1 1 1\n", encoding="ascii")
    source_top.write_text("[ system ]\nsource\n", encoding="ascii")

    def fake_cleanup(audit_dir: Path, **_kwargs):
        workdir = audit_dir / "workdir"
        final = workdir / "final.gro"
        final.write_text("final\n0\n1 1 1\n", encoding="ascii")
        cleanup_engine.write_json(
            audit_dir / "final_qc.json",
            {"accepted": True, "final_structure": str(final)},
        )
        cleanup_engine.write_json(
            audit_dir / "cleanup_loop_audit.json", {"accepted": True}
        )
        (audit_dir / "cleanup_loop_summary.csv").write_text(
            "accepted\ntrue\n", encoding="ascii"
        )
        return {"accepted": True}

    monkeypatch.setattr(cleanup_engine, "run_copolymer_cleanup", fake_cleanup)
    monkeypatch.setattr(
        cleanup_engine,
        "audit_network_connectivity",
        lambda *_args, **_kwargs: {"accepted": True},
    )
    package = tmp_path / "package"
    audit = run_cleanup_profile(
        package,
        source_gro=source_gro,
        source_topology=source_top,
        system="XLINKED",
        contract=CleanupContract(
            profile=CleanupProfile.POST_CROSSLINK_PRODUCT,
            expected_component_count=1,
            crosslinker_resname="XLK",
        ),
        request_gpu=False,
    )

    assert audit["accepted"] is True
    assert {Path(value).name for value in audit["published_compatibility_files"]} == {
        "final_qc.json",
        "cleanup_loop_audit.json",
        "cleanup_loop_summary.csv",
    }
    assert (package / "final_qc.json").is_file()
