from __future__ import annotations

import json
from pathlib import Path

import pytest

from crosspargen import cli
from crosspargen.dry2d_integrated import _system_seed_offset
from crosspargen.target_system import (
    audit_target_system_stage,
    build_target_system,
    write_target_system,
)


def _write_chemistry_package(path: Path) -> Path:
    path.mkdir(parents=True)
    normalized = {
        "created_at": "ignored-by-fingerprint",
        "ordered_CU": [
            {
                "normalized": "[*:1]CC[*:2]",
                "net_charge": 0,
                "resp_cap": {
                    "left_resp_cap": "C[*]",
                    "right_resp_cap": "C[*]",
                },
                "branch_eligible": False,
                "port_semantics": {"1": "previous CU", "2": "next CU"},
            },
            {
                "normalized": "[*:1]CNC[*:2]",
                "net_charge": 0,
                "resp_cap": {
                    "left_resp_cap": "C[*]",
                    "right_resp_cap": "C[*]",
                },
                "branch_eligible": True,
                "port_semantics": {"1": "previous CU", "2": "next CU"},
            },
        ],
        "branching_indices": [1],
        "branching_residue": {
            "normalized": "[*:1]C[N+]([*:3])C[*:2]",
            "port_semantics": {
                "1": "previous CU",
                "2": "next CU",
                "3": "crosslinker",
            },
        },
        "crosslinker": {
            "normalized": "[*:1]CC[*:2]",
            "port_semantics": {"1": "branch A", "2": "branch B"},
        },
        "charge_constraints": {
            "CU_charge": [0, 0],
            "crosslinked_product_target_charge": 2,
        },
    }
    (path / "normalized_chemical_input.json").write_text(
        json.dumps(normalized), encoding="utf-8"
    )
    (path / "chemical_input_audit.json").write_text(
        json.dumps({"name": "probe"}), encoding="utf-8"
    )
    return path


def test_nondefault_target_scale_is_written_and_verified(tmp_path: Path) -> None:
    package = _write_chemistry_package(tmp_path / "source_package")
    run_dir = tmp_path / "run"
    target = build_target_system(
        package,
        chains=4,
        cus_per_chain=20,
        crosslinks=4,
    )
    assert target.crus_per_chain == 10
    assert target.eligible_sites_per_chain == 10
    assert target.eligible_sites_total == 40
    assert target.expected_endpoints_per_chain == 2
    assert target.expected_counterions == 8
    assert target.counterion_species == "CL"
    assert target.counterion_charge_e == -1.0
    assert target.box_height_nm == 12.0

    payload = write_target_system(
        package,
        run_dir,
        target,
        source_package=package,
        original_cli_tokens=("dry2d-build", "--chains", "4"),
    )
    assert payload["target_fingerprint"] == target.fingerprint
    assert json.loads((package / "target_system.json").read_text())[
        "target_fingerprint"
    ] == target.fingerprint
    assert json.loads((run_dir / "target_system.json").read_text())[
        "target_fingerprint"
    ] == target.fingerprint
    audit = audit_target_system_stage(
        package,
        stage="unit_test",
        expected_fingerprint=target.fingerprint,
    )
    assert audit["accepted"] is True


def test_bromide_counterion_is_carried_into_target_fingerprint(
    tmp_path: Path,
) -> None:
    chloride_package = _write_chemistry_package(tmp_path / "chloride")
    bromide_package = _write_chemistry_package(tmp_path / "bromide")
    bromide_payload = json.loads(
        (bromide_package / "normalized_chemical_input.json").read_text()
    )
    bromide_payload["charge_constraints"]["counterion_species"] = "BR"
    bromide_payload["charge_constraints"]["counterion_charge_e"] = -1
    (bromide_package / "normalized_chemical_input.json").write_text(
        json.dumps(bromide_payload), encoding="utf-8"
    )

    chloride = build_target_system(
        chloride_package, chains=4, cus_per_chain=20, crosslinks=4
    )
    bromide = build_target_system(
        bromide_package, chains=4, cus_per_chain=20, crosslinks=4
    )

    assert chloride.counterion_species == "CL"
    assert bromide.counterion_species == "BR"
    assert bromide.expected_counterions == 8
    assert bromide.fingerprint != chloride.fingerprint


def test_negative_crosslinked_product_uses_sodium_counterions(
    tmp_path: Path,
) -> None:
    package = _write_chemistry_package(tmp_path / "negative_product")
    payload = json.loads(
        (package / "normalized_chemical_input.json").read_text(encoding="utf-8")
    )
    payload["charge_constraints"].update(
        {
            "crosslinked_product_target_charge": -2,
            "counterion_species": "NA",
            "counterion_charge_e": 1,
        }
    )
    (package / "normalized_chemical_input.json").write_text(
        json.dumps(payload), encoding="utf-8"
    )

    target = build_target_system(
        package,
        chains=4,
        cus_per_chain=20,
        crosslinks=4,
    )

    assert target.crosslinked_product_charge == -2
    assert target.counterion_species == "NA"
    assert target.counterion_charge_e == 1.0
    assert target.expected_counterions == 8


def test_counterion_charge_sign_mismatch_fails_closed(tmp_path: Path) -> None:
    package = _write_chemistry_package(tmp_path / "wrong_sign")
    payload = json.loads(
        (package / "normalized_chemical_input.json").read_text(encoding="utf-8")
    )
    payload["charge_constraints"].update(
        {
            "crosslinked_product_target_charge": -2,
            "counterion_species": "CL",
        }
    )
    (package / "normalized_chemical_input.json").write_text(
        json.dumps(payload), encoding="utf-8"
    )

    with pytest.raises(ValueError, match="requires a monovalent cation"):
        build_target_system(
            package,
            chains=4,
            cus_per_chain=20,
            crosslinks=4,
        )


def test_schema3_target_migrates_counterion_charge_without_rebuild(
    tmp_path: Path,
) -> None:
    package = _write_chemistry_package(tmp_path / "legacy_package")
    run_dir = tmp_path / "legacy_run"
    target = build_target_system(
        package,
        chains=4,
        cus_per_chain=20,
        crosslinks=4,
    )
    legacy = {
        "schema_version": 3,
        **target.core_payload,
        "target_fingerprint": "legacy-schema-3-fingerprint",
        "source_package": str(package),
        "staged_package": str(package),
        "run_dir": str(run_dir),
        "original_cli_tokens": [],
    }
    legacy.pop("counterion_charge_e")
    package.mkdir(parents=True, exist_ok=True)
    run_dir.mkdir(parents=True, exist_ok=True)
    for path in (package / "target_system.json", run_dir / "target_system.json"):
        path.write_text(json.dumps(legacy), encoding="utf-8")

    migrated = write_target_system(
        package,
        run_dir,
        target,
        source_package=package,
    )

    assert migrated["schema_version"] == 4
    assert migrated["counterion_charge_e"] == -1.0
    assert migrated["target_fingerprint"] == target.fingerprint


def test_periodic_3d_target_records_full_box_contract(tmp_path: Path) -> None:
    package = _write_chemistry_package(tmp_path / "bulk_package")
    target = build_target_system(
        package,
        chains=4,
        cus_per_chain=20,
        crosslinks=4,
        geometry_mode="periodic_3d_bulk",
        box_lengths_nm=(8.0, 9.0, 10.0),
    )
    assert target.geometry_mode == "periodic_3d_bulk"
    assert target.box_lengths_nm == (8.0, 9.0, 10.0)
    assert target.core_payload["box_lengths_nm"] == [8.0, 9.0, 10.0]


def test_dry2d_explicit_xy_box_is_part_of_target_fingerprint(tmp_path: Path) -> None:
    package = _write_chemistry_package(tmp_path / "dry_package")
    automatic = build_target_system(
        package,
        chains=4,
        cus_per_chain=20,
        crosslinks=4,
        box_height_nm=10.0,
    )
    explicit = build_target_system(
        package,
        chains=4,
        cus_per_chain=20,
        crosslinks=4,
        box_height_nm=10.0,
        box_lengths_nm=(20.0, 21.0, 10.0),
    )

    assert explicit.core_payload["box_lengths_nm"] == [20.0, 21.0, 10.0]
    assert automatic.fingerprint != explicit.fingerprint


def test_legacy_single_cru_package_can_be_rebuilt_at_another_dp(
    tmp_path: Path,
) -> None:
    package = _write_chemistry_package(tmp_path / "legacy")
    normalized_path = package / "normalized_chemical_input.json"
    normalized = json.loads(normalized_path.read_text())
    normalized["architecture"] = {
        "mode": "legacy_single_cru",
        "expanded_sequence": [
            {"cu_library_index": index % 2} for index in range(20)
        ],
    }
    normalized_path.write_text(json.dumps(normalized), encoding="utf-8")

    target = build_target_system(
        package,
        chains=4,
        cus_per_chain=40,
        crosslinks=4,
    )
    assert target.cus_per_chain == 40
    assert target.crus_per_chain == 20


@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_bulk3d_build_cli_forwards_geometry_and_box(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    package = _write_chemistry_package(tmp_path / "package")
    run_dir = tmp_path / "bulk_run"
    captured: dict[str, object] = {}

    def fake_run(system_label: str, **kwargs: object) -> dict[str, object]:
        captured["system_label"] = system_label
        captured.update(kwargs)
        return {"accepted": True}

    monkeypatch.setattr(cli, "run_one_dry2d_system", fake_run)
    args = cli.build_parser().parse_args(
        [
            "bulk3d-build",
            "--package-dir",
            str(package),
            "--run-dir",
            str(run_dir),
            "--chains",
            "4",
            "--cus-per-chain",
            "20",
            "--crosslinks",
            "4",
            "--box-nm",
            "8",
            "9",
            "10",
        ]
    )
    assert args.func(args) == 0
    assert captured["geometry_mode"] == "periodic_3d_bulk"
    assert captured["box_nm"] == (8.0, 9.0, 10.0)


@pytest.mark.parametrize(
    ("chains", "cus_per_chain", "crosslinks", "message"),
    [
        (0, 20, 4, "chains must be greater than zero"),
        (4, 21, 4, "integer multiple"),
        (4, 20, 21, "requested endpoints exceed"),
        (4, 20, 3, "divisible by chains"),
    ],
)
def test_invalid_target_scales_are_rejected(
    tmp_path: Path,
    chains: int,
    cus_per_chain: int,
    crosslinks: int,
    message: str,
) -> None:
    package = _write_chemistry_package(tmp_path / "package")
    with pytest.raises(ValueError, match=message):
        build_target_system(
            package,
            chains=chains,
            cus_per_chain=cus_per_chain,
            crosslinks=crosslinks,
        )


def test_target_contract_cannot_be_silently_replaced(tmp_path: Path) -> None:
    package = _write_chemistry_package(tmp_path / "package")
    run_dir = tmp_path / "run"
    original = build_target_system(
        package, chains=4, cus_per_chain=20, crosslinks=4
    )
    write_target_system(
        package, run_dir, original, source_package=package
    )
    incompatible = build_target_system(
        package, chains=4, cus_per_chain=20, crosslinks=6
    )
    with pytest.raises(ValueError, match="incompatible target contract"):
        write_target_system(
            package, run_dir, incompatible, source_package=package
        )


@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_dry2d_build_cli_forwards_explicit_package_and_scale(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    package = _write_chemistry_package(tmp_path / "package")
    run_dir = tmp_path / "run"
    captured = {}

    def fake_run(system_label: str, **kwargs: object) -> dict[str, object]:
        captured["system_label"] = system_label
        captured.update(kwargs)
        return {"accepted": True}

    monkeypatch.setattr(cli, "run_one_dry2d_system", fake_run)
    parser = cli.build_parser()
    args = parser.parse_args(
        [
            "dry2d-build",
            "--package-dir",
            str(package),
            "--run-dir",
            str(run_dir),
            "--chains",
            "4",
            "--cus-per-chain",
            "20",
            "--crosslinks",
            "4",
            "--candidate-count",
            "1",
        ]
    )
    assert args.func(args) == 0
    assert captured["system_label"] == "probe"
    assert captured["source_package"] == package.resolve()
    assert captured["package_dir_override"] == (run_dir / "package").resolve()
    assert captured["chains"] == 4
    assert captured["cus_per_chain"] == 20
    assert captured["crosslinks"] == 4
    assert captured["box_height_nm"] == 12.0


@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_dry2d_build_inherits_scale_from_copolymer_target_contract(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    package = _write_chemistry_package(tmp_path / "package")
    run_dir = tmp_path / "run"
    target = build_target_system(
        package, chains=4, cus_per_chain=20, crosslinks=4
    )
    write_target_system(
        package, package, target, source_package=package
    )
    captured = {}

    def fake_run(system_label: str, **kwargs: object) -> dict[str, object]:
        captured["system_label"] = system_label
        captured.update(kwargs)
        return {"accepted": True}

    monkeypatch.setattr(cli, "run_one_dry2d_system", fake_run)
    args = cli.build_parser().parse_args(
        [
            "dry2d-build",
            "--package-dir",
            str(package),
            "--run-dir",
            str(run_dir),
            "--candidate-count",
            "1",
        ]
    )

    assert args.func(args) == 0
    assert captured["chains"] == 4
    assert captured["cus_per_chain"] == 20
    assert captured["crosslinks"] == 4
    assert captured["box_height_nm"] == 12.0


@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_dry2d_build_inherits_nondefault_box_height(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    package = _write_chemistry_package(tmp_path / "package")
    run_dir = tmp_path / "run"
    target = build_target_system(
        package,
        chains=4,
        cus_per_chain=20,
        crosslinks=4,
        box_height_nm=18.5,
    )
    write_target_system(package, package, target, source_package=package)
    captured: dict[str, object] = {}

    def fake_run(system_label: str, **kwargs: object) -> dict[str, object]:
        captured.update(kwargs)
        return {"accepted": True}

    monkeypatch.setattr(cli, "run_one_dry2d_system", fake_run)
    args = cli.build_parser().parse_args(
        [
            "dry2d-build",
            "--package-dir",
            str(package),
            "--run-dir",
            str(run_dir),
            "--candidate-count",
            "1",
        ]
    )

    assert args.func(args) == 0
    assert captured["box_height_nm"] == 18.5


@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_dry2d_build_rejects_box_height_conflict(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    package = _write_chemistry_package(tmp_path / "package")
    target = build_target_system(
        package,
        chains=4,
        cus_per_chain=20,
        crosslinks=4,
        box_height_nm=18.5,
    )
    write_target_system(package, package, target, source_package=package)
    args = cli.build_parser().parse_args(
        [
            "dry2d-build",
            "--package-dir",
            str(package),
            "--run-dir",
            str(tmp_path / "run"),
            "--box-height-nm",
            "12",
        ]
    )

    assert args.func(args) == 2
    assert "--box-height-nm=12.0 conflicts" in capsys.readouterr().err


@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_dry2d_build_rejects_scale_conflicting_with_package_contract(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    package = _write_chemistry_package(tmp_path / "package")
    target = build_target_system(
        package, chains=4, cus_per_chain=20, crosslinks=4
    )
    write_target_system(
        package, package, target, source_package=package
    )
    args = cli.build_parser().parse_args(
        [
            "dry2d-build",
            "--package-dir",
            str(package),
            "--run-dir",
            str(tmp_path / "run"),
            "--chains",
            "6",
        ]
    )

    assert args.func(args) == 2
    assert "conflicts with the chemistry package target contract" in capsys.readouterr().err


@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_ordinary_dry2d_can_override_package_chain_count_and_box_height(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    package = _write_chemistry_package(tmp_path / "package")
    normalized_path = package / "normalized_chemical_input.json"
    normalized = json.loads(normalized_path.read_text(encoding="utf-8"))
    normalized["polymer_mode"] = "ordinary_polymer"
    normalized["branching_indices"] = []
    normalized_path.write_text(json.dumps(normalized), encoding="utf-8")
    stored = build_target_system(
        package, chains=4, cus_per_chain=20, crosslinks=0, box_height_nm=12.0
    )
    write_target_system(package, package, stored, source_package=package)
    captured: dict[str, object] = {}

    def fake_run(system_label: str, **kwargs: object) -> dict[str, object]:
        captured.update(kwargs)
        return {"accepted": True}

    monkeypatch.setattr(cli, "run_one_dry2d_system", fake_run)
    args = cli.build_parser().parse_args(
        [
            "dry2d-build",
            "--package-dir",
            str(package),
            "--run-dir",
            str(tmp_path / "new_height_run"),
            "--chains",
            "14",
            "--cus-per-chain",
            "20",
            "--crosslinks",
            "0",
            "--box-height-nm",
            "6.70",
        ]
    )

    assert args.func(args) == 0
    assert captured["chains"] == 14
    assert captured["cus_per_chain"] == 20
    assert captured["box_height_nm"] == 6.70
    assert captured["crosslinks"] == 0

    args.cus_per_chain = 22
    assert args.func(args) == 2
    args.cus_per_chain = 20
    args.crosslinks = 1
    assert args.func(args) == 2
    args.crosslinks = 0
    args.geometry_mode = "periodic_3d_bulk"
    assert args.func(args) == 2


def test_counterion_seed_offset_supports_generic_system_labels() -> None:
    assert _system_seed_offset("181") == 181
    assert _system_seed_offset("custom-system") == _system_seed_offset(
        "custom-system"
    )
    assert _system_seed_offset("custom-system") != _system_seed_offset(
        "other-system"
    )
