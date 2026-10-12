from __future__ import annotations

from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace

import pytest

import crosspargen.cleanup_engine as cleanup_engine
import crosspargen.pe_aromatic_cleanup as pe_aromatic_cleanup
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
    audit_path = Path(first["audit_dir"]) / "cleanup_profile_audit.json"
    portable = cleanup_engine.read_json(audit_path)
    for key in ("final_structure", "final_topology"):
        current = Path(portable[key]).resolve()
        relative = current.relative_to(package.resolve())
        portable[key] = str(
            Path("/scratch/old-slurm-job")
            / package.parent.name
            / package.name
            / relative
        )
    cleanup_engine.write_json(audit_path, portable)
    second = run_cleanup_profile(
        package,
        source_gro=source_gro,
        source_topology=source_top,
        system="PVP",
        contract=contract,
        request_gpu=False,
        required_resume_action="reuse",
    )

    assert first["accepted"] is True
    assert second["accepted"] is True
    assert second["reused_existing_completed_stage"] is True
    assert second["resume_status"] == "valid"
    assert Path(second["final_structure"]).is_file()
    assert Path(second["final_topology"]).is_file()
    assert str(second["final_structure"]).startswith(str(package.resolve()))
    assert str(second["final_topology"]).startswith(str(package.resolve()))
    assert second["resume_path_migration"] == {
        "final_structure_rebased": True,
        "final_topology_rebased": True,
    }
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


def test_legacy_cleanup_topology_recovers_interrupted_swap(tmp_path: Path) -> None:
    production = tmp_path / "topol.top"
    expanded = tmp_path / "topol_qc_expanded.top"
    backup = tmp_path / ".topol_gromacs_original.top"
    expanded.write_text("expanded\n", encoding="ascii")
    backup.write_text("production\n", encoding="ascii")
    production.symlink_to(expanded.name)

    with _legacy_cleanup_topology(tmp_path):
        assert production.is_symlink()
        assert production.read_text(encoding="ascii") == "expanded\n"

    assert not backup.exists()
    assert not production.is_symlink()
    assert production.read_text(encoding="ascii") == "production\n"


def test_legacy_cleanup_topology_recovers_missing_production(tmp_path: Path) -> None:
    production = tmp_path / "topol.top"
    expanded = tmp_path / "topol_qc_expanded.top"
    backup = tmp_path / ".topol_gromacs_original.top"
    expanded.write_text("expanded\n", encoding="ascii")
    backup.write_text("production\n", encoding="ascii")

    with _legacy_cleanup_topology(tmp_path):
        assert production.is_symlink()
        assert production.read_text(encoding="ascii") == "expanded\n"

    assert not backup.exists()
    assert production.read_text(encoding="ascii") == "production\n"


def test_legacy_cleanup_topology_rejects_ambiguous_backup(tmp_path: Path) -> None:
    production = tmp_path / "topol.top"
    expanded = tmp_path / "topol_qc_expanded.top"
    backup = tmp_path / ".topol_gromacs_original.top"
    production.write_text("current production\n", encoding="ascii")
    expanded.write_text("expanded\n", encoding="ascii")
    backup.write_text("unknown backup\n", encoding="ascii")

    with pytest.raises(FileExistsError, match="Ambiguous stale topology backup"):
        with _legacy_cleanup_topology(tmp_path):
            pass

    assert production.read_text(encoding="ascii") == "current production\n"
    assert backup.read_text(encoding="ascii") == "unknown backup\n"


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


def _pre_em_qc(*, bond_fail: int = 0, angle_fail: int = 0) -> dict:
    return {
        "accepted_geometry": bond_fail == 0 and angle_fail == 0,
        "bond": {"missing_param_count": 0, "fail_count": bond_fail},
        "angle": {"missing_params": 0, "fail_count": angle_fail},
        "detect": {"piercing_count": 0},
        "planarity": {"failure_count": 0},
    }


def test_pre_em_repair_relaxes_angles_after_reference_geometry_is_clean(
    monkeypatch, tmp_path: Path
) -> None:
    reference_calls: list[str] = []

    def fake_reference_cleanup(
        _workdir, current, _prefix, _args, *, initial_qc
    ):
        reference_calls.append(current)
        assert initial_qc is not None
        return "soft.gro", {
            "bond": {"missing_param_count": 0, "fail_count": 0},
            "detect": {"piercing_count": 0},
        }, [{"kind": "legacy_soft"}]

    qc_results = iter([_pre_em_qc(angle_fail=7), _pre_em_qc()])
    monkeypatch.setattr(
        pe_aromatic_cleanup,
        "_load_reference_cleanup_module",
        lambda: SimpleNamespace(cleanup_to_soft_clean=fake_reference_cleanup),
    )
    monkeypatch.setattr(
        pe_aromatic_cleanup,
        "_legacy_cleanup_topology",
        lambda _workdir: nullcontext(),
    )
    monkeypatch.setattr(
        pe_aromatic_cleanup, "_qc", lambda *_args, **_kwargs: next(qc_results)
    )
    monkeypatch.setattr(
        pe_aromatic_cleanup,
        "_run_pre_em_angle_relief",
        lambda *_args, **_kwargs: (
            "angle_relief.gro",
            {"kind": "pre_em_angle_relief"},
        ),
    )

    gro, qc, steps = pe_aromatic_cleanup._repair_to_pre_em_clean(
        tmp_path,
        "start.gro",
        _pre_em_qc(bond_fail=1),
        "repair",
        jobs=8,
        ntomp=8,
    )

    assert gro == "angle_relief.gro"
    assert qc["accepted_geometry"] is True
    assert reference_calls == ["start.gro"]
    assert [step["kind"] for step in steps] == [
        "legacy_soft",
        "crosspargen_full_geometry_qc",
        "pre_em_angle_relief",
    ]
    assert steps[-1]["qc"]["angle"]["fail_count"] == 0


def test_pre_em_angle_relief_reenters_soft_cleanup_when_bonds_need_repair(
    monkeypatch, tmp_path: Path
) -> None:
    reference_calls: list[tuple[str, int]] = []

    def fake_reference_cleanup(
        _workdir, current, _prefix, _args, *, initial_qc
    ):
        reference_calls.append((current, initial_qc["bond"]["fail_count"]))
        output = "soft1.gro" if len(reference_calls) == 1 else "soft2.gro"
        return output, {
            "bond": {"missing_param_count": 0, "fail_count": 0},
            "detect": {"piercing_count": 0},
        }, [{"kind": f"legacy_soft_{len(reference_calls)}"}]

    qc_results = iter(
        [
            _pre_em_qc(angle_fail=7),
            _pre_em_qc(bond_fail=2),
            _pre_em_qc(),
        ]
    )
    monkeypatch.setattr(
        pe_aromatic_cleanup,
        "_load_reference_cleanup_module",
        lambda: SimpleNamespace(cleanup_to_soft_clean=fake_reference_cleanup),
    )
    monkeypatch.setattr(
        pe_aromatic_cleanup,
        "_legacy_cleanup_topology",
        lambda _workdir: nullcontext(),
    )
    monkeypatch.setattr(
        pe_aromatic_cleanup, "_qc", lambda *_args, **_kwargs: next(qc_results)
    )
    monkeypatch.setattr(
        pe_aromatic_cleanup,
        "_run_pre_em_angle_relief",
        lambda *_args, **_kwargs: (
            "angle_relief.gro",
            {"kind": "pre_em_angle_relief"},
        ),
    )

    gro, qc, steps = pe_aromatic_cleanup._repair_to_pre_em_clean(
        tmp_path,
        "start.gro",
        _pre_em_qc(bond_fail=1),
        "repair",
        jobs=8,
        ntomp=8,
    )

    assert gro == "soft2.gro"
    assert qc["accepted_geometry"] is True
    assert reference_calls == [("start.gro", 1), ("angle_relief.gro", 2)]
    assert [step["kind"] for step in steps] == [
        "legacy_soft_1",
        "crosspargen_full_geometry_qc",
        "pre_em_angle_relief",
        "legacy_soft_2",
        "crosspargen_full_geometry_qc",
    ]


@pytest.mark.parametrize(
    ("parallel_dry2d_lammps", "expected_np", "expected_fallback"),
    [(False, 1, False), (True, 8, True)],
)
def test_pre_em_repair_parallel_dry2d_is_explicit_opt_in(
    monkeypatch,
    tmp_path: Path,
    parallel_dry2d_lammps: bool,
    expected_np: int,
    expected_fallback: bool,
) -> None:
    observed: dict[str, object] = {}

    def fake_reference_cleanup(
        _workdir, current, _prefix, args, *, initial_qc
    ):
        observed["lammps_np"] = args.lammps_np
        observed["allow_serial_fallback"] = args.allow_serial_fallback
        return current, initial_qc, []

    monkeypatch.setattr(
        pe_aromatic_cleanup,
        "_load_reference_cleanup_module",
        lambda: SimpleNamespace(cleanup_to_soft_clean=fake_reference_cleanup),
    )
    monkeypatch.setattr(
        pe_aromatic_cleanup,
        "_legacy_cleanup_topology",
        lambda _workdir: nullcontext(),
    )
    monkeypatch.setattr(
        pe_aromatic_cleanup, "_qc", lambda *_args, **_kwargs: _pre_em_qc()
    )

    pe_aromatic_cleanup._repair_to_pre_em_clean(
        tmp_path,
        "start.gro",
        _pre_em_qc(bond_fail=1),
        "repair",
        jobs=8,
        ntomp=8,
        pbc_dimensions="xy",
        lammps_ranks=8,
        parallel_dry2d_lammps=parallel_dry2d_lammps,
    )

    assert observed == {
        "lammps_np": expected_np,
        "allow_serial_fallback": expected_fallback,
    }


def test_pre_em_angle_relief_uses_expanded_multi_molecule_topology(
    monkeypatch, tmp_path: Path
) -> None:
    (tmp_path / "topol.top").write_text("production\n", encoding="utf-8")
    (tmp_path / "topol_qc_expanded.top").write_text("expanded\n", encoding="utf-8")

    def fake_run(command, workdir, _log_path):
        assert command[command.index("--top") + 1] == "topol_qc_expanded.top"
        out_name = command[command.index("--out") + 1]
        summary_name = command[command.index("--summary") + 1]
        (workdir / out_name).write_text("relieved\n", encoding="utf-8")
        (workdir / summary_name).write_text("{}\n", encoding="utf-8")
        return 0

    monkeypatch.setattr(pe_aromatic_cleanup, "_run_logged", fake_run)

    gro, audit = pe_aromatic_cleanup._run_pre_em_angle_relief(
        tmp_path,
        "input.gro",
        "repair",
    )

    assert gro == "repair_angle_relief.gro"
    assert audit["topology"] == str(tmp_path / "topol_qc_expanded.top")
