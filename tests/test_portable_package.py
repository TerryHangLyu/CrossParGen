from __future__ import annotations

import json
import os
import zipfile
from types import SimpleNamespace
from pathlib import Path

import pytest

from crosspargen import cli
from crosspargen.portable_package import (
    CPGPKG_SCHEMA,
    chain_source_portability_warnings,
    export_cpgpkg,
    extract_cpgpkg,
    forcefield_directory_name,
    sha256_file,
    validate_cpgpkg,
)


def test_legacy_chain_source_reports_portability_warnings() -> None:
    warnings = chain_source_portability_warnings(
        {
            "box_nm": [15.12, 15.12, 15.12],
            "minimum_interchain_distance_nm": 0.25,
            "maximum_trials_per_chain": 500000,
            "random_seed": 42,
        }
    )

    assert len(warnings) == 3
    assert "legacy top-level box_nm" in warnings[0]
    assert "packing settings" in warnings[1]
    assert "current portable schema" in warnings[2]


def _json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload) + "\n", encoding="utf-8")


def _complete_source(root: Path) -> Path:
    root.mkdir(parents=True)
    _json(
        root / "normalized_chemical_input.json",
        {
            "name": "Pyridine 181",
            "force_field_backend": "ligpargen-full",
            "polymer_mode": "crosslinked_polymer",
            "ordered_CU": [{"normalized": "[*:1]CC[*:2]"}] * 10,
        },
    )
    _json(root / "chemical_input_audit.json", {"name": "PYRIDINE_181"})
    _json(root / "copolymer_input_package_summary.json", {"created_at": "2026-09-24T00:00:00Z"})
    _json(root / "residue_state_plan.json", {"polymer": "PYRIDINE_181"})
    _json(root / "resp_cap_audit.json", {"accepted": True})
    _json(root / "cu_state_projected_atom_types_audit.json", {"success": True})
    _json(root / "cu_state_resp_fit_audit.json", {"success": True, "production_ready": True, "uncovered_projected_atom_count": 0})
    _json(root / "cu_state_constrained_resp_charges.json", {"charges": []})
    _json(root / "cu_state_rounded_residue_resp_charges.json", {"charges": []})
    _json(root / "parameter_readiness_audit.json", {"production_ready": True})
    (root / "cu_state_projected_atom_types.csv").write_text("atom,type\n1,CT\n", encoding="utf-8")
    (root / "cu_state_residue_charge_table.csv").write_text("atom,charge\n1,0\n", encoding="utf-8")
    _json(
        root / "cu_state_bonded_coverage.json",
        {"accepted": True, "unresolved_unique_requirement_count": 0},
    )
    _json(root / "polyconf_topology_probe_audit.json", {"accepted": True})

    for directory in ("cru_neighborhood_typing", "cu_state_resp_models"):
        (root / directory).mkdir()
        (root / directory / "evidence.txt").write_text(directory, encoding="utf-8")
    _json(
        root / "ligpargen_full/ligpargen_full_audit.json",
        {
            "success": True,
            "production_ready": True,
            "forcefield_dir": str(root / "generated_forcefield/LIGPARGEN_FULL.ff"),
            "source_isolation_gate": {"accepted": True},
        },
    )

    forcefield = root / "generated_forcefield/LIGPARGEN_FULL.ff"
    forcefield.mkdir(parents=True)
    for name in (
        "forcefield.itp",
        "ffnonbonded.itp",
        "ffbonded.itp",
        "aminoacids.rtp",
        "specbond.dat",
    ):
        (forcefield / name).write_text(f"; {name}\n", encoding="utf-8")
    (root / "generated_forcefield/specbond.dat").write_text("; root copy\n", encoding="utf-8")

    source = root / "uncrosslinked_chain_source"
    source.mkdir()
    (source / "chain.pdb").write_text("END\n", encoding="ascii")
    _json(source / "chain.audit.json", {"accepted": True, "residue_count": 150})
    _json(
        source / "source.json",
        {
            "accepted": True,
            "active_forcefield": "LIGPARGEN_FULL.ff",
            "chain_pdb": "chain.pdb",
            "chain_audit": "chain.audit.json",
            "box_nm": [15.12, 15.12, 15.12],
            "minimum_interchain_distance_nm": 0.25,
            "maximum_trials_per_chain": 500000,
            "random_seed": 42,
        },
    )
    return root


def test_forcefield_name_does_not_duplicate_backend_or_charge_labels() -> None:
    assert forcefield_directory_name(
        "PYRIDINE_181_LIGPARGEN_RESP", "ligpargen-full"
    ) == "PYRIDINE_181_LIGPARGEN_FULL.ff"


def test_auto_resp_finalizer_runs_topology_gate_then_exports(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    source = _complete_source(tmp_path / "source")
    calls: list[str] = []
    forcefield = source / "generated_forcefield/PYRIDINE_181_LIGPARGEN_FULL.ff"

    def fake_normalize(*_args, **_kwargs):
        calls.append("rename")
        return forcefield

    def fake_probe(*_args, **kwargs):
        calls.append(f"probe:{kwargs['cus_per_chain']}")
        return {"accepted": True}

    def fake_export(*_args, **_kwargs):
        readiness = json.loads((source / "parameter_readiness_audit.json").read_text())
        assert readiness["production_ready"] is True
        assert readiness["final_gates"]["topology_probe_accepted"] is True
        calls.append("export")
        return {
            "archive": str(source / "PYRIDINE_181.cpgpkg"),
            "archive_sha256": "a" * 64,
            "package_id": "b" * 64,
            "forcefield_directory": forcefield.name,
        }

    monkeypatch.setattr(cli, "normalize_forcefield_directory", fake_normalize)
    monkeypatch.setattr(
        cli,
        "resolve_md_runtime",
        lambda **_kwargs: {"tools": {"gmx": {"executable": "/managed/gmx"}}},
    )
    monkeypatch.setattr(cli, "run_polyconf_topology_probe", fake_probe)
    monkeypatch.setattr(cli, "export_cpgpkg", fake_export)
    audit: dict[str, object] = {"stages": []}
    result = cli._finalize_portable_chemistry_package(
        source,
        SimpleNamespace(
            auto_portable_package=True,
            cus_per_chain=150,
            gmx_command=None,
            portable_package_out=None,
        ),
        audit,
    )

    assert result is not None
    assert calls == ["rename", "probe:150", "export"]
    assert audit["portable_package_id"] == "b" * 64
    assert [row["stage"] for row in audit["stages"]] == [
        "portable_package_pdb2gmx_grompp_probe",
        "final_parameter_readiness",
        "immutable_cpgpkg_export",
    ]


def test_export_validate_extract_is_content_addressed_and_system_named(
    tmp_path: Path,
) -> None:
    source = _complete_source(tmp_path / "source")
    first = export_cpgpkg(source, tmp_path / "first.cpgpkg")
    second = export_cpgpkg(source, tmp_path / "second.cpgpkg")

    assert first["package_id"] == second["package_id"]
    assert first["archive_sha256"] == second["archive_sha256"]
    assert first["forcefield_directory"] == "PYRIDINE_181_LIGPARGEN_FULL.ff"
    assert oct((tmp_path / "first.cpgpkg").stat().st_mode & 0o777) == "0o444"

    validation = validate_cpgpkg(tmp_path / "first.cpgpkg")
    assert validation["accepted"] is True
    assert validation["warnings"] == []
    assert validation["manifest"]["schema"] == CPGPKG_SCHEMA
    assert validation["manifest"]["boss_or_ligpargen_required_for_build"] is False

    extracted = extract_cpgpkg(tmp_path / "first.cpgpkg", tmp_path / "cache")
    payload = Path(extracted["payload_dir"])
    named_ff = payload / "generated_forcefield/PYRIDINE_181_LIGPARGEN_FULL.ff"
    assert named_ff.is_dir()
    source_contract = json.loads(
        (payload / "uncrosslinked_chain_source/source.json").read_text()
    )
    assert source_contract["active_forcefield"] == named_ff.name
    assert source_contract["schema"] == "crosspargen.uncrosslinked_chain_source/v2"
    assert "box_nm" not in source_contract
    assert source_contract["box_provenance"]["legacy_box_nm"] == [
        15.12,
        15.12,
        15.12,
    ]
    assert source_contract["box_provenance"]["usable_as_build_default"] is False
    assert source_contract["legacy_packing_context"]["random_seed"] == 42
    reused = extract_cpgpkg(tmp_path / "first.cpgpkg", tmp_path / "cache")
    assert reused["reused"] is True
    normalized = payload / "normalized_chemical_input.json"
    normalized.chmod(0o644)
    normalized.write_text('{"tampered": true}\n', encoding="utf-8")
    repaired = extract_cpgpkg(tmp_path / "first.cpgpkg", tmp_path / "cache")
    assert repaired["reused"] is False
    assert sha256_file(Path(repaired["payload_dir"]) / normalized.name) == (
        validation["manifest"]["chemistry_sha256"]
    )


def test_validation_rejects_modified_archive(tmp_path: Path) -> None:
    source = _complete_source(tmp_path / "source")
    output = tmp_path / "probe.cpgpkg"
    export_cpgpkg(source, output)
    output.chmod(0o644)
    with pytest.warns(UserWarning, match="Duplicate name"):
        with zipfile.ZipFile(output, "a") as archive:
            archive.writestr(
                "payload/normalized_chemical_input.json", b'{"tampered": true}\n'
            )
    assert validate_cpgpkg(output)["accepted"] is False


def test_export_fails_closed_without_topology_probe(tmp_path: Path) -> None:
    source = _complete_source(tmp_path / "source")
    (source / "polyconf_topology_probe_audit.json").unlink()
    with pytest.raises(RuntimeError, match="topology probe"):
        export_cpgpkg(source, tmp_path / "blocked.cpgpkg")


@pytest.mark.parametrize(
    ("command", "geometry", "box_args", "expected_box"),
    [
        ("dry2d-build", "dry_2d_membrane", [], None),
        (
            "dry2d-build",
            "dry_2d_membrane",
            ["--box-nm", "20", "21", "10"],
            (20.0, 21.0, 10.0),
        ),
        (
            "bulk3d-build",
            "periodic_3d_bulk",
            ["--box-nm", "8", "9", "10"],
            (8.0, 9.0, 10.0),
        ),
    ],
)
@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_build_commands_consume_the_same_immutable_archive(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    command: str,
    geometry: str,
    box_args: list[str],
    expected_box: tuple[float, float, float] | None,
) -> None:
    source = _complete_source(tmp_path / "source")
    if command == "bulk3d-build":
        normalized_path = source / "normalized_chemical_input.json"
        normalized = json.loads(normalized_path.read_text(encoding="utf-8"))
        normalized["branching_indices"] = [0]
        _json(normalized_path, normalized)
    archive = tmp_path / "pyridine181.cpgpkg"
    export_cpgpkg(source, archive)
    captured: dict[str, object] = {}

    def fake_run(system_label: str, **kwargs: object) -> dict[str, object]:
        captured["system_label"] = system_label
        captured.update(kwargs)
        return {"accepted": True}

    monkeypatch.setattr(cli, "run_one_dry2d_system", fake_run)
    run_dir = tmp_path / f"run-{command}"
    args = cli.build_parser().parse_args(
        [
            command,
            "--chemistry-package",
            str(archive),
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
            *box_args,
        ]
    )
    assert args.func(args) == 0
    extracted = Path(str(captured["source_package"]))
    assert extracted.is_dir()
    assert extracted.parent.parent == run_dir / ".cpgpkg"
    assert captured["geometry_mode"] == geometry
    assert captured["box_nm"] == expected_box
    assert list((extracted / "generated_forcefield").glob("*.ff"))[0].name == (
        "PYRIDINE_181_LIGPARGEN_FULL.ff"
    )


def test_pyridine_transfer_packages_match_committed_regression_answers() -> None:
    repository = Path(__file__).resolve().parents[1]
    reference_root = Path(
        os.environ.get("CROSSPARGEN_REGRESSION_PACKAGE_ROOT", repository.parent)
    )
    baseline = json.loads(
        (repository / "configs/cpgpkg_pyridine_series_regression.json").read_text()
    )
    checked = 0
    for system, expected in baseline["systems"].items():
        package = (
            reference_root
            / f"system{system}_crosspargen_dry2d_transfer_20260924"
            / "chemistry_package"
        )
        if not package.is_dir():
            continue
        forcefields = list((package / "generated_forcefield").glob("*.ff"))
        assert len(forcefields) == 1
        forcefield = forcefields[0]
        observed = {
            "system_name": json.loads(
                (package / "chemical_input_audit.json").read_text()
            )["name"],
            "normalized_chemical_input_sha256": sha256_file(
                package / "normalized_chemical_input.json"
            ),
            "resp_charge_table_sha256": sha256_file(
                package / "cu_state_residue_charge_table.csv"
            ),
            "aminoacids_rtp_sha256": sha256_file(forcefield / "aminoacids.rtp"),
            "ffnonbonded_itp_sha256": sha256_file(forcefield / "ffnonbonded.itp"),
            "ffbonded_itp_sha256": sha256_file(forcefield / "ffbonded.itp"),
            "resp_model_count": len(
                list((package / "cu_state_resp_models").glob("*_audit.json"))
            ),
            "polyconf_template_count": len(
                json.loads(
                    (
                        package
                        / "uncrosslinked_chain_source/template_generation_audit.json"
                    ).read_text()
                )["templates"]
            ),
        }
        assert observed == expected
        checked += 1
    if checked == 0:
        pytest.skip("external 091/181/271/361 migration packages are not installed")
    assert checked == 4
