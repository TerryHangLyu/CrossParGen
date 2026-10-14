from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pytest

import crosspargen.dry2d_integrated as dry2d
from crosspargen.dry2d_integrated import (
    add_chloride_counterions,
    add_chloride_counterions_with_retries,
    audit_existing_chloride_counterions,
    run_counterion_final_validation,
)
from crosspargen.dry2d_stage_resume import (
    COUNTERION_INSERTION_POLICY_VERSION,
    evaluate_counterion_resume,
)
from crosspargen.fixed_z_box import DRY2D_WALL_CLEARANCE_POLICY_VERSION


def _gro_line(atom_id: int, resid: int, resname: str, atomname: str) -> str:
    return (
        f"{resid:5d}{resname:<5s}{atomname:>5s}{atom_id:5d}"
        f"{0.3 * atom_id:8.3f}{0.3:8.3f}{0.3:8.3f}"
    )


def _write_case(tmp_path: Path) -> tuple[Path, dict[str, object], Path]:
    package = tmp_path / "package"
    ff_dir = package / "generated_forcefield" / "probe.ff"
    ff_dir.mkdir(parents=True)
    (ff_dir / "ions.itp").write_text("; test ions\n", encoding="utf-8")

    raw_dir = tmp_path / "raw"
    probe_dir = raw_dir / "topology_probe"
    probe_dir.mkdir(parents=True)
    gro_text = (
        "charged network\n2\n"
        + _gro_line(1, 1, "POL", "C1")
        + "\n"
        + _gro_line(2, 1, "POL", "C2")
        + "\n  3.0 3.0 3.0\n"
    )
    source_gro = probe_dir / "conf.gro"
    source_gro.write_text(gro_text, encoding="utf-8")
    (raw_dir / "conf.gro").write_text(gro_text, encoding="utf-8")
    source_top = probe_dir / "topol.top"
    source_top.write_text(
        "[ atoms ]\n"
        "1 opls 1 POL C1 1 1.000 12.0\n"
        "2 opls 1 POL C2 1 1.000 12.0\n\n"
        "[ bonds ]\n1 2 1\n\n"
        "[ system ]\nprobe\n\n"
        "[ molecules ]\nPOL 1\n",
        encoding="utf-8",
    )
    topology: dict[str, object] = {
        "success": True,
        "coordinates": str(source_gro),
        "topology": str(source_top),
        "total_charge_e": 2.0,
    }
    return package, topology, raw_dir


def _write_large_counterion_case(
    tmp_path: Path,
    *,
    charge: int = 240,
) -> tuple[Path, dict[str, object], Path]:
    package, topology, raw_dir = _write_case(tmp_path)
    source_gro = Path(str(topology["coordinates"]))
    text = source_gro.read_text(encoding="utf-8").replace(
        "  3.0 3.0 3.0", " 20.0 20.0 10.0"
    )
    source_gro.write_text(text, encoding="utf-8")
    (raw_dir / "conf.gro").write_text(text, encoding="utf-8")
    topology["total_charge_e"] = float(charge)
    return package, topology, raw_dir


def _write_neutral_case(tmp_path: Path) -> tuple[Path, dict[str, object], Path]:
    package, topology, raw_dir = _write_case(tmp_path)
    topology["total_charge_e"] = 0.0
    source_topology = Path(str(topology["topology"]))
    source_topology.write_text(
        source_topology.read_text(encoding="utf-8").replace(
            "1.000 12.0", "0.000 12.0"
        ),
        encoding="utf-8",
    )
    shutil.copy2(source_topology, raw_dir / "topol.top")
    return package, topology, raw_dir


def test_neutral_network_counterion_stage_is_an_immutable_resumable_noop(
    tmp_path: Path,
) -> None:
    package, topology, raw_dir = _write_neutral_case(tmp_path)
    before_gro = dry2d._sha256_file(raw_dir / "conf.gro")
    before_top = dry2d._sha256_file(raw_dir / "topol.top")

    result = add_chloride_counterions_with_retries(
        package,
        topology,
        system="neutral",
        count=0,
        pbc_dimensions="xy",
        counterion_species="NONE",
    )

    assert result["passed"] is True
    assert result["executed"] is False
    assert result["no_op"] is True
    assert result["counterion"] == "NONE"
    assert result["counterion_count"] == 0
    assert result["placement_trials"] == 0
    assert result["counterion_forcefield"] is None
    assert dry2d._sha256_file(raw_dir / "conf.gro") == before_gro
    assert dry2d._sha256_file(raw_dir / "topol.top") == before_top
    assert not (package / "systemneutral_counterion_forcefield_audit.json").exists()
    attempts = json.loads(
        (package / "systemneutral_counterion_insertion_attempts.json").read_text(
            encoding="utf-8"
        )
    )
    assert attempts["policy"] == "neutral_no_counterion_passthrough"
    assert attempts["attempts"][0]["attempt"] == "not_applicable"

    assessment = evaluate_counterion_resume(
        package / "systemneutral_counterion_insertion_audit.json",
        current_gro=raw_dir / "conf.gro",
        current_topology=raw_dir / "topol.top",
        source_topology=raw_dir / "topol.top",
        expected_count=0,
        expected_pbc_dimensions="xy",
        expected_policy_version=COUNTERION_INSERTION_POLICY_VERSION,
        expected_wall_policy_version=DRY2D_WALL_CLEARANCE_POLICY_VERSION,
        required_wall_clearance_nm=0.25,
        fresh_wall_clearance_passed=True,
        expected_counterion_species="NONE",
    )
    assert assessment["status"] == "valid"
    assert assessment["reusable"] is True


@pytest.mark.parametrize(
    ("charge", "count", "species", "message"),
    [
        (1.0, 0, "NONE", "requires a neutral source topology"),
        (0.0, 0, "CL", "must declare counterion species NONE"),
        (0.0, 1, "NONE", "positive counterion count cannot use NONE"),
    ],
)
def test_counterion_contract_mismatches_fail_closed(
    tmp_path: Path,
    charge: float,
    count: int,
    species: str,
    message: str,
) -> None:
    package, topology, _raw_dir = _write_neutral_case(tmp_path)
    topology["total_charge_e"] = charge

    with pytest.raises(ValueError, match=message):
        add_chloride_counterions(
            package,
            topology,
            system="mismatch",
            count=count,
            pbc_dimensions="xy",
            counterion_species=species,
        )


def _gro_coords_by_resname(path: Path, resname: str) -> np.ndarray:
    lines = path.read_text(encoding="utf-8").splitlines()
    atom_count = int(lines[1])
    return np.asarray(
        [
            [float(row[20:28]), float(row[28:36]), float(row[36:44])]
            for row in lines[2 : 2 + atom_count]
            if row[5:10].strip() == resname
        ]
    )


def test_counterions_are_inserted_before_cleanup_and_reused_idempotently(
    tmp_path: Path,
) -> None:
    package, topology, raw_dir = _write_case(tmp_path)
    first = add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xy",
    )
    assert first["passed"]
    assert not first.get("reused_existing_counterions", False)
    assert first["pre_insertion_centering"]["global_z_translation_nm"] == pytest.approx(
        1.2
    )
    polymer = _gro_coords_by_resname(raw_dir / "conf.gro", "POL")
    assert polymer[:, 2].tolist() == pytest.approx([1.5, 1.5], abs=1.0e-3)

    installed = audit_existing_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        gro_path=raw_dir / "conf.gro",
        top_path=raw_dir / "topol.top",
        phase="unit_test_installed_counterions",
    )
    assert installed["passed"]
    assert installed["gro_counterion_count"] == 2
    assert installed["topology_counterion_count"] == 2
    assert installed["effective_total_charge_e"] == "0.0"
    assert installed["expected_neutral_charge_e"] == "0.0"
    assert installed["counterion_count"] == 2

    resumed = add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        source_gro_override=raw_dir / "conf.gro",
        min_distance_nm=0.1,
        pbc_dimensions="xy",
    )
    assert resumed["passed"]
    assert resumed["reuse_provenance_validation"]["pre_insertion_centering"] is True
    assert resumed["reused_existing_counterions"]
    assert resumed["minimum_requested_distance_nm"] == 0.1
    assert installed["gro_counterion_count"] == 2


def test_bromide_counterions_are_inserted_counted_and_reused(
    tmp_path: Path,
) -> None:
    package, topology, raw_dir = _write_case(tmp_path)
    first = add_chloride_counterions(
        package,
        topology,
        system="a03",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xy",
        counterion_species="BR",
    )

    assert first["passed"] is True
    assert first["counterion"] == "BR"
    assert first["counterion_charge_e"] == -1.0
    assert _gro_coords_by_resname(raw_dir / "conf.gro", "BR").shape == (2, 3)
    assert dry2d._count_gro_resname(raw_dir / "conf.gro", "CL") == 0
    assert dry2d._count_topology_molecules(raw_dir / "topol.top", "BR") == 2

    reused = add_chloride_counterions(
        package,
        topology,
        system="a03",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xy",
        counterion_species="BR",
    )
    assert reused["passed"] is True
    assert reused["reused_existing_counterions"] is True
    assert reused["counterion"] == "BR"


def test_sodium_counterions_neutralize_a_negative_network_and_are_reused(
    tmp_path: Path,
) -> None:
    package, topology, raw_dir = _write_case(tmp_path)
    topology["total_charge_e"] = -2.0
    first = add_chloride_counterions(
        package,
        topology,
        system="negative",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xy",
        counterion_species="NA",
    )

    assert first["passed"] is True
    assert first["counterion"] == "NA"
    assert first["counterion_charge_e"] == 1.0
    assert first["expected_neutral_charge_e"] == pytest.approx(0.0)
    assert _gro_coords_by_resname(raw_dir / "conf.gro", "NA").shape == (2, 3)
    assert dry2d._count_topology_molecules(raw_dir / "topol.top", "NA") == 2

    reused = add_chloride_counterions(
        package,
        topology,
        system="negative",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xy",
        counterion_species="NA",
    )
    assert reused["passed"] is True
    assert reused["reused_existing_counterions"] is True
    assert reused["counterion"] == "NA"


def test_counterion_reuse_accepts_the_recorded_named_output_path(
    tmp_path: Path,
) -> None:
    package, topology, _raw_dir = _write_case(tmp_path)
    first = add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xy",
    )

    resumed = add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        source_gro_override=Path(first["output_gro"]),
        min_distance_nm=0.1,
        pbc_dimensions="xy",
    )

    assert resumed["reused_existing_counterions"] is True
    assert all(resumed["reuse_provenance_validation"].values())


def test_final_validation_consumes_cleanup_terminal_topology_pair(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    package, topology, raw_dir = _write_case(tmp_path)
    inserted = add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xy",
    )
    assert inserted["passed"]

    cleanup_dir = package / "cleanup_profiles" / "post_crosslink_product" / "workdir"
    cleanup_dir.mkdir(parents=True)
    cleanup_gro = cleanup_dir / "final_lbfgs.gro"
    cleanup_top = cleanup_dir / "topol.top"
    shutil.copy2(raw_dir / "conf.gro", cleanup_gro)
    shutil.copy2(raw_dir / "topol.top", cleanup_top)

    # Reproduce a resumed run where the raw topology predates counterion
    # insertion but the trusted downstream cleanup checkpoint is complete.
    dry2d._remove_topology_molecule_in_place(raw_dir / "topol.top", "CL")

    import crosspargen.membrane_geometry_qc as membrane_qc
    import crosspargen.pe_aromatic_cleanup as cleanup
    import crosspargen.topology as topology_module

    captured_lbfgs: dict[str, object] = {}

    def fake_lbfgs(
        workdir: Path,
        gro: str,
        prefix: str,
        *_args: object,
        **_kwargs: object,
    ) -> tuple[str, dict[str, object]]:
        captured_lbfgs.update(_kwargs)
        output = workdir / f"{prefix}.gro"
        shutil.copy2(workdir / gro, output)
        return output.name, {"lbfgs_ok": True, "maximum_force": 10.0}

    monkeypatch.setattr(cleanup, "_run_lbfgs", fake_lbfgs)
    monkeypatch.setattr(
        cleanup,
        "_qc",
        lambda *_args, **_kwargs: {
            "bond": {"missing_param_count": 0, "fail_count": 0},
            "detect": {"piercing_count": 0},
            "angle": {"missing_params": 0, "fail_count": 0},
            "planarity": {"failure_count": 0},
        },
    )
    monkeypatch.setattr(
        membrane_qc,
        "run_membrane_visual_geometry_qc",
        lambda *_args, **_kwargs: {"accepted_membrane_geometry": True},
    )
    monkeypatch.setattr(
        topology_module,
        "audit_network_connectivity",
        lambda *_args, **_kwargs: {"accepted": True, "component_count": 1},
    )

    result = run_counterion_final_validation(
        package,
        topology,
        system="probe",
        count=2,
        source_gro_override=cleanup_gro,
        source_topology_override=cleanup_top,
    )

    assert result["accepted"] is True
    assert result["counterions"]["topology_counterion_count"] == 2
    assert result["validation_input_source"] == "cleanup_profile_terminal"
    assert Path(result["validation_input_topology"]) == cleanup_top.resolve()
    assert Path(result["final_topology"]) == cleanup_top.resolve()
    mdp_text = str(captured_lbfgs["mdp_text"])
    assert "pbc                     = xy" in mdp_text
    assert "nwall                   = 2" in mdp_text
    assert "wall-atomtype           = W W" in mdp_text


def test_neutral_final_validation_reuses_cleanup_em_without_an_ion_em(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    package, topology, raw_dir = _write_neutral_case(tmp_path)
    insertion = add_chloride_counterions_with_retries(
        package,
        topology,
        system="neutral",
        count=0,
        pbc_dimensions="xy",
        counterion_species="NONE",
    )
    assert insertion["passed"] is True

    cleanup_dir = package / "cleanup_profiles" / "post_crosslink_product" / "workdir"
    cleanup_dir.mkdir(parents=True)
    cleanup_gro = cleanup_dir / "final_lbfgs.gro"
    cleanup_top = cleanup_dir / "topol.top"
    shutil.copy2(raw_dir / "conf.gro", cleanup_gro)
    shutil.copy2(raw_dir / "topol.top", cleanup_top)
    (package / "final_qc.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "final_structure": str(cleanup_gro),
                "final_topology": str(cleanup_top),
                "bond_fail_count": 0,
                "angle_fail_count": 0,
                "piercing_count": 0,
                "missing_params": 0,
                "angle_missing_params": 0,
                "Fmax": 12.0,
                "Fmax_limit": 500.0,
            }
        ),
        encoding="utf-8",
    )

    import crosspargen.pe_aromatic_cleanup as cleanup
    import crosspargen.topology as topology_module

    monkeypatch.setattr(
        cleanup,
        "_run_lbfgs",
        lambda *_args, **_kwargs: pytest.fail(
            "neutral no-counterion validation must not rerun GROMACS EM"
        ),
    )
    monkeypatch.setattr(
        topology_module,
        "audit_network_connectivity",
        lambda *_args, **_kwargs: {"accepted": True, "component_count": 1},
    )

    result = run_counterion_final_validation(
        package,
        topology,
        system="neutral",
        count=0,
        source_gro_override=cleanup_gro,
        source_topology_override=cleanup_top,
        counterion_species="NONE",
    )

    assert result["accepted"] is True
    assert result["counterions"]["passed"] is True
    assert result["final_em"]["skipped"] is True
    assert result["final_gro"] == str(cleanup_gro.resolve())
    published = json.loads((package / "final_qc.json").read_text(encoding="utf-8"))
    assert published["accepted"] is True
    assert published["counterions"] == {
        "counterion": "NONE",
        "count": 0,
        "expected_neutral_charge_e": "0.0",
    }


def test_counterion_xyz_placement_uses_periodic_spatial_index(
    tmp_path: Path,
) -> None:
    package, topology, _raw_dir = _write_case(tmp_path)

    result = add_chloride_counterions(
        package,
        topology,
        system="probe_xyz",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xyz",
    )

    assert result["passed"]
    assert result["placement_distance_index"] == "scipy_ckdtree_periodic_xyz"


def test_partial_existing_counterions_are_rejected_instead_of_duplicated(
    tmp_path: Path,
) -> None:
    package, topology, raw_dir = _write_case(tmp_path)
    add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xy",
    )
    top = raw_dir / "topol.top"
    top.write_text(top.read_text(encoding="utf-8") + "CL 1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Refusing non-idempotent chloride insertion"):
        add_chloride_counterions(
            package,
            topology,
            system="probe",
            count=2,
            source_gro_override=raw_dir / "conf.gro",
            min_distance_nm=0.1,
            pbc_dimensions="xy",
        )


def test_counterion_retry_policy_uses_the_validated_second_clearance(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls: list[tuple[float, int]] = []

    def fake_add(*_args: object, **kwargs: object) -> dict[str, object]:
        clearance = float(kwargs["min_distance_nm"])
        seed = int(kwargs["seed"])
        calls.append((clearance, seed))
        if clearance == 0.35:
            raise RuntimeError("Could only place 236 of 240 chloride ions")
        return {"passed": True, "placement_trials": 20312}

    monkeypatch.setattr(dry2d, "add_chloride_counterions", fake_add)
    result = add_chloride_counterions_with_retries(
        tmp_path,
        {"success": True},
        system="181_ADIPATE_B3LYP",
        count=240,
        pbc_dimensions="xy",
    )

    assert result["passed"]
    assert [clearance for clearance, _seed in calls] == [0.35, 0.30]
    assert calls[1][1] - calls[0][1] == 1000


@pytest.mark.parametrize("system", ["091", "181", "271", "361"])
def test_production_count_dry2d_counterions_stay_inside_wall_safe_interval(
    tmp_path: Path,
    system: str,
) -> None:
    package, topology, raw_dir = _write_large_counterion_case(tmp_path / system)

    result = add_chloride_counterions(
        package,
        topology,
        system=system,
        count=240,
        min_distance_nm=0.30,
        pbc_dimensions="xy",
    )

    chloride = _gro_coords_by_resname(raw_dir / "conf.gro", "CL")
    polymer = _gro_coords_by_resname(raw_dir / "conf.gro", "POL")
    assert chloride.shape == (240, 3)
    assert float(chloride[:, 2].min()) >= 0.25
    assert float(chloride[:, 2].max()) <= 9.75
    assert result["required_wall_clearance_nm"] == 0.25
    assert result["counterion_wall_clearance_passed"] is True
    assert result["z_sampling_interval_nm"] == [0.25, 9.75]
    assert result["wall_clearance_audit"]["accepted"] is True
    assert result["insertion_config"]["clearance_semantics"] == (
        "counterion_placement_margin"
    )
    assert result["insertion_config"]["wall_model"]["cutoff_A"] == pytest.approx(
        2.0 ** (1.0 / 6.0)
    )

    # x/y are periodic and z is physical for dry2d, matching insertion logic.
    delta = chloride[:, None, :] - polymer[None, :, :]
    delta[:, :, :2] -= np.round(delta[:, :, :2] / 20.0) * 20.0
    assert float(np.sqrt(np.sum(delta * delta, axis=2)).min()) >= 0.30 - 1.0e-3
    ion_delta = chloride[:, None, :] - chloride[None, :, :]
    ion_delta[:, :, :2] -= np.round(ion_delta[:, :, :2] / 20.0) * 20.0
    ion_distances = np.sqrt(np.sum(ion_delta * ion_delta, axis=2))
    ion_distances[np.diag_indices_from(ion_distances)] = np.inf
    assert float(ion_distances.min()) >= 0.30 - 1.0e-3


def test_bulk3d_counterion_sampling_keeps_full_periodic_z_interval(
    tmp_path: Path,
) -> None:
    package, topology, _raw_dir = _write_large_counterion_case(tmp_path, charge=2)

    result = add_chloride_counterions(
        package,
        topology,
        system="bulk",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xyz",
    )

    assert result["required_wall_clearance_nm"] == 0.0
    assert result["z_sampling_interval_nm"] == [0.0, 10.0]
    assert result["insertion_config"]["wall_model"] is None
    assert result["placement_distance_index"] == "scipy_ckdtree_periodic_xyz"


def test_legacy_counterion_audit_is_not_reused_and_is_reinserted_deterministically(
    tmp_path: Path,
) -> None:
    package, topology, raw_dir = _write_case(tmp_path)
    add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xy",
    )
    audit_path = package / "systemprobe_counterion_insertion_audit.json"
    old_audit = json.loads(audit_path.read_text(encoding="utf-8"))
    for key in (
        "counterion_insertion_policy_version",
        "wall_clearance_policy_version",
        "required_wall_clearance_nm",
        "insertion_config_sha256",
        "output_gro_sha256",
        "output_topology_sha256",
    ):
        old_audit.pop(key, None)
    audit_path.write_text(json.dumps(old_audit), encoding="utf-8")
    bundled_ions = raw_dir / "probe.ff" / "ions.itp"
    bundled_ions.chmod(0o444)

    recovered = add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        source_gro_override=raw_dir / "conf.gro",
        min_distance_nm=0.1,
        pbc_dimensions="xy",
    )
    stale = json.loads(
        (package / "systemprobe_stale_counterion_audit.json").read_text(
            encoding="utf-8"
        )
    )
    assert stale["passed"] is False
    assert "policy_version" in stale["failures"]
    assert stale["deterministic_reinsertion_allowed"] is True
    assert stale["recovery"]["gro"]["removed_atom_count"] == 2
    assert stale["recovery"]["topology"]["removed_molecule_count"] == 2
    assert recovered["stale_counterion_audit_recovered"] is True
    assert recovered["counterion_count"] == 2
    assert bundled_ions.read_text(encoding="utf-8") == "; test ions\n"
    assert dry2d._count_gro_resname(raw_dir / "conf.gro", "CL") == 2


def test_missing_lineage_and_gromacs_only_topology_change_are_migrated(
    tmp_path: Path,
) -> None:
    package, topology, raw_dir = _write_case(tmp_path)
    first = add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        min_distance_nm=0.35,
        pbc_dimensions="xy",
    )
    audit_path = package / "systemprobe_counterion_insertion_audit.json"
    legacy = json.loads(audit_path.read_text(encoding="utf-8"))
    legacy.pop("source_gro_sha256_before_insertion")
    legacy["source_topology_sha256_before_insertion"] = "legacy-byte-hash"
    audit_path.write_text(json.dumps(legacy), encoding="utf-8")
    source_top = Path(str(topology["topology"]))
    source_top.write_text(
        '#ifdef POSRES\n#include "posre.itp"\n#endif\n'
        + source_top.read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    before_gro = dry2d._sha256_file(raw_dir / "conf.gro")
    before_top = dry2d._sha256_file(raw_dir / "topol.top")

    resumed = add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        source_gro_override=raw_dir / "conf.gro",
        min_distance_nm=0.35,
        pbc_dimensions="xy",
        required_resume_action="migrate_then_reuse",
    )

    assert resumed["reused_existing_counterions"] is True
    assert resumed["resume_status"] == "migrated_valid"
    assert dry2d._sha256_file(raw_dir / "conf.gro") == before_gro
    assert dry2d._sha256_file(raw_dir / "topol.top") == before_top
    migration = package / "systemprobe_counterion_insertion_audit_migration_audit.json"
    assert json.loads(migration.read_text(encoding="utf-8"))["accepted"] is True
    assert first["output_gro_sha256"] == before_gro


def test_planned_counterion_reuse_fails_closed_before_changed_seed_mutation(
    tmp_path: Path,
) -> None:
    package, topology, raw_dir = _write_case(tmp_path)
    add_chloride_counterions(
        package,
        topology,
        system="probe",
        count=2,
        min_distance_nm=0.1,
        pbc_dimensions="xy",
    )
    before = (
        dry2d._sha256_file(raw_dir / "conf.gro"),
        dry2d._sha256_file(raw_dir / "topol.top"),
    )

    with pytest.raises(RuntimeError, match="accepted_resume_plan_runtime_mismatch"):
        add_chloride_counterions(
            package,
            topology,
            system="probe",
            count=2,
            source_gro_override=raw_dir / "conf.gro",
            seed=999,
            min_distance_nm=0.1,
            pbc_dimensions="xy",
            required_resume_action="reuse",
        )

    assert (
        dry2d._sha256_file(raw_dir / "conf.gro"),
        dry2d._sha256_file(raw_dir / "topol.top"),
    ) == before


def test_retry_wrapper_does_not_swallow_resume_contract_mismatch(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def mismatch(*_args: object, **_kwargs: object) -> dict[str, object]:
        raise RuntimeError("accepted_resume_plan_runtime_mismatch: test")

    monkeypatch.setattr(dry2d, "add_chloride_counterions", mismatch)

    with pytest.raises(RuntimeError, match="accepted_resume_plan_runtime_mismatch"):
        add_chloride_counterions_with_retries(
            tmp_path,
            {"success": True},
            system="091",
            count=240,
            pbc_dimensions="xy",
            required_resume_action="reuse",
        )
