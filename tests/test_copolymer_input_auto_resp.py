from __future__ import annotations

import argparse
import json
from pathlib import Path

from crosspargen import cli


def _args() -> argparse.Namespace:
    return argparse.Namespace(
        orca="orca",
        resp_max_parallel=1,
        resp_nprocs=16,
        foyer_python=None,
        foyer_xml=None,
        source_forcefield=None,
    )


def test_auto_resp_runs_fail_closed_stage_order(monkeypatch, tmp_path: Path) -> None:
    calls: list[tuple[str, object]] = []

    def fake_typing(package_dir, **kwargs):
        calls.append(("typing", kwargs["run_foyer"]))
        (package_dir / "cu_state_projected_atom_types_audit.json").write_text(
            json.dumps(
                {
                    "success": True,
                    "projected_atom_count": 782,
                    "missing_atom_type_count": 0,
                }
            ),
            encoding="utf-8",
        )
        return {"accepted": True}

    def fake_coverage(package_dir, **kwargs):
        calls.append(("coverage", kwargs["source_forcefield"]))
        return {
            "accepted": True,
            "unique_requirement_count": 360,
            "unresolved_unique_requirement_count": 0,
        }

    def fake_resp(package_dir, **kwargs):
        calls.append(
            (
                "resp",
                (kwargs["max_parallel"], kwargs["nprocs_override"]),
            )
        )
        return {
            "success": True,
            "production_ready": True,
            "charge_row_count": 782,
            "uncovered_projected_atom_count": 0,
        }

    def fake_package(package_dir):
        calls.append(("package", package_dir))
        return {
            "success": True,
            "forcefield_dir": str(package_dir / "generated_forcefield/probe.ff"),
            "missing_atomtype_rows": [],
        }

    monkeypatch.setattr(cli, "write_cu_state_typing_contexts", fake_typing)
    monkeypatch.setattr(cli, "write_cu_state_bonded_coverage", fake_coverage)
    monkeypatch.setattr(cli, "run_cu_state_resp", fake_resp)
    monkeypatch.setattr(cli, "write_cu_state_gromacs_package", fake_package)

    audit = cli._run_copolymer_input_auto_resp(tmp_path, _args())

    assert audit["success"] is True
    assert audit["status"] == "complete"
    assert [row["stage"] for row in audit["stages"]] == [
        "chemical_input",
        "foyer_atom_typing",
        "bonded_parameter_coverage",
        "qm_resp",
        "gromacs_forcefield_package",
    ]
    assert calls == [
        ("typing", True),
        ("coverage", None),
        ("resp", (1, 16)),
        ("package", tmp_path),
    ]


def test_auto_resp_blocks_when_forcefield_package_fails(
    monkeypatch, tmp_path: Path
) -> None:
    def fake_typing(package_dir, **_kwargs):
        (package_dir / "cu_state_projected_atom_types_audit.json").write_text(
            json.dumps(
                {
                    "success": True,
                    "projected_atom_count": 10,
                    "missing_atom_type_count": 0,
                }
            ),
            encoding="utf-8",
        )
        return {"accepted": True}

    monkeypatch.setattr(cli, "write_cu_state_typing_contexts", fake_typing)
    monkeypatch.setattr(
        cli,
        "write_cu_state_bonded_coverage",
        lambda *_args, **_kwargs: {
            "accepted": True,
            "unique_requirement_count": 1,
            "unresolved_unique_requirement_count": 0,
        },
    )
    monkeypatch.setattr(
        cli,
        "run_cu_state_resp",
        lambda *_args, **_kwargs: {
            "success": True,
            "production_ready": True,
            "charge_row_count": 10,
            "uncovered_projected_atom_count": 0,
        },
    )
    monkeypatch.setattr(
        cli,
        "write_cu_state_gromacs_package",
        lambda *_args, **_kwargs: {
            "success": False,
            "forcefield_dir": None,
            "missing_atomtype_rows": ["XPYN"],
        },
    )

    audit = cli._run_copolymer_input_auto_resp(tmp_path, _args())

    assert audit["success"] is False
    assert audit["blocked_at"] == "gromacs_forcefield_package"
    assert audit["stages"][-1]["missing_atomtype_count"] == 1


def test_auto_resp_does_not_run_orca_after_coverage_failure(
    monkeypatch, tmp_path: Path
) -> None:
    def fake_typing(package_dir, **_kwargs):
        (package_dir / "cu_state_projected_atom_types_audit.json").write_text(
            json.dumps(
                {
                    "success": True,
                    "projected_atom_count": 10,
                    "missing_atom_type_count": 0,
                }
            ),
            encoding="utf-8",
        )
        return {"accepted": True}

    monkeypatch.setattr(cli, "write_cu_state_typing_contexts", fake_typing)
    monkeypatch.setattr(
        cli,
        "write_cu_state_bonded_coverage",
        lambda *_args, **_kwargs: {
            "accepted": False,
            "unique_requirement_count": 1,
            "unresolved_unique_requirement_count": 1,
        },
    )
    monkeypatch.setattr(
        cli,
        "run_cu_state_resp",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("ORCA must not run after failed coverage")
        ),
    )

    audit = cli._run_copolymer_input_auto_resp(tmp_path, _args())

    assert audit["success"] is False
    assert audit["status"] == "blocked"
    assert audit["blocked_at"] == "bonded_parameter_coverage"


def test_copolymer_input_auto_resp_cli_defaults() -> None:
    args = cli.build_parser().parse_args(
        [
            "copolymer-input",
            "--name",
            "PE",
            "--CRU",
            "[*]CC[*]",
            "--branching-residue",
            "[*:1]C([*:3])C[*:2]",
            "--branching-index",
            "0",
            "--crosslinker",
            "[*]CC[*]",
            "--CU-charge",
            "0",
            "--auto-resp",
            "--out-dir",
            "runs/pe",
        ]
    )

    assert args.auto_resp is True
    assert args.resp_max_parallel == 1
    assert 1 <= args.resp_nprocs <= 16
    assert args.chains is None
    assert args.cus_per_chain is None
    assert args.crosslinks is None
    assert args.missing_parameter_policy == "fail"
    assert args.ligpargen_max_atoms == 200
    assert args.ligpargen_max_contexts == 3
    assert args.freq == "yes"


def test_copolymer_input_accepts_explicit_no_frequency_mode() -> None:
    args = cli.build_parser().parse_args(
        [
            "copolymer-input", "--name", "PE", "--CRU", "[*]CC[*]",
            "--CU-charge", "0", "--auto-resp", "--freq", "no",
            "--out-dir", "runs/pe",
        ]
    )
    assert args.freq == "no"


def test_auto_resp_ligpargen_policy_repairs_coverage_before_resp(
    monkeypatch, tmp_path: Path
) -> None:
    calls: list[str] = []

    def fake_typing(package_dir, **_kwargs):
        (package_dir / "cu_state_projected_atom_types_audit.json").write_text(
            json.dumps(
                {
                    "success": True,
                    "projected_atom_count": 4,
                    "missing_atom_type_count": 0,
                }
            ),
            encoding="utf-8",
        )
        return {"accepted": True}

    coverage_results = iter(
        [
            {
                "accepted": False,
                "unique_requirement_count": 1,
                "unresolved_unique_requirement_count": 1,
            },
            {
                "accepted": True,
                "unique_requirement_count": 1,
                "unresolved_unique_requirement_count": 0,
            },
        ]
    )

    def fake_coverage(*_args, **_kwargs):
        calls.append("coverage")
        return next(coverage_results)

    def fake_ligpargen(*_args, **_kwargs):
        calls.append("ligpargen")
        return {"accepted": True, "applied_row_count": 1}

    def fake_resp(*_args, **_kwargs):
        calls.append("resp")
        return {
            "success": True,
            "production_ready": True,
            "charge_row_count": 4,
            "uncovered_projected_atom_count": 0,
        }

    monkeypatch.setattr(cli, "write_cu_state_typing_contexts", fake_typing)
    monkeypatch.setattr(cli, "write_cu_state_bonded_coverage", fake_coverage)
    monkeypatch.setattr(
        cli, "generate_ligpargen_provisional_parameters", fake_ligpargen
    )
    monkeypatch.setattr(cli, "run_cu_state_resp", fake_resp)
    monkeypatch.setattr(
        cli,
        "write_cu_state_gromacs_package",
        lambda package_dir: {
            "success": True,
            "forcefield_dir": str(package_dir / "probe.ff"),
            "missing_atomtype_rows": [],
        },
    )
    args = _args()
    args.missing_parameter_policy = "ligpargen-provisional"
    args.ligpargen_command = None
    args.ligpargen_bossdir = None
    args.ligpargen_fragment_radius = 2

    audit = cli._run_copolymer_input_auto_resp(tmp_path, args)

    assert audit["success"] is True
    assert calls == ["coverage", "ligpargen", "coverage", "resp"]
    assert [row["stage"] for row in audit["stages"]][2:5] == [
        "bonded_parameter_coverage",
        "ligpargen_provisional_parameters",
        "bonded_parameter_coverage_after_ligpargen",
    ]


def test_copolymer_input_cli_accepts_target_scale() -> None:
    args = cli.build_parser().parse_args(
        [
            "copolymer-input",
            "--name",
            "PE",
            "--CRU",
            "[*]CC[*]",
            "--branching-residue",
            "[*:1]C([*:3])C[*:2]",
            "--branching-index",
            "0",
            "--crosslinker",
            "[*]CC[*]",
            "--CU-charge",
            "0",
            "--chains",
            "10",
            "--cus-per-chain",
            "150",
            "--crosslinks",
            "120",
            "--out-dir",
            "runs/pe",
        ]
    )

    assert (args.chains, args.cus_per_chain, args.crosslinks) == (10, 150, 120)


def test_auto_dry2d_implies_auto_resp_and_launches_full_workflow(
    monkeypatch, tmp_path: Path
) -> None:
    package_dir = tmp_path / "package"
    captured = {}

    def fake_input(out_dir, **kwargs):
        out_dir.mkdir(parents=True)
        captured["input_kwargs"] = kwargs
        return {"passed": True, "out_dir": str(out_dir)}

    def fake_pipeline(out_dir, _args):
        captured["pipeline_package"] = out_dir
        return {
            "success": True,
            "status": "complete",
            "forcefield_dir": str(out_dir / "generated_forcefield/probe.ff"),
            "stages": [],
        }

    def fake_dry2d(args):
        captured["dry2d_args"] = args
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
            "--branching-residue",
            "[*:1]C([*:3])C[*:2]",
            "--branching-index",
            "0",
            "--crosslinker",
            "[*]CC[*]",
            "--CU-charge",
            "0",
            "--chains",
            "4",
            "--cus-per-chain",
            "12",
            "--crosslinks",
            "2",
            "--auto-dry2d",
            "--out-dir",
            str(package_dir),
        ]
    )

    assert args.auto_resp is False
    assert args.func(args) == 0
    assert captured["pipeline_package"] == package_dir
    dry2d_args = captured["dry2d_args"]
    assert dry2d_args.package_dir == str(package_dir)
    assert dry2d_args.run_dir == str(tmp_path / "package_dry2d")
    assert dry2d_args.chains is None
    assert dry2d_args.execute_topology is True
    assert dry2d_args.execute_cleanup is True
    assert dry2d_args.execute_formal_annealing is True
    assert dry2d_args.anneal_until_energy_saturated is True
    final_audit = json.loads(
        (package_dir / "copolymer_auto_resp_pipeline_audit.json").read_text()
    )
    assert final_audit["success"] is True
    assert final_audit["stages"][-1]["stage"] == "dry2d_build"


def test_one_command_crosslinked_ligpargen_resp_launches_dry2d(
    monkeypatch, tmp_path: Path
) -> None:
    package_dir = tmp_path / "ligpargen_crosslinked"
    captured: dict[str, object] = {}

    def fake_input(out_dir, **kwargs):
        out_dir.mkdir(parents=True)
        captured["input_backend"] = kwargs["force_field_backend"]
        return {"passed": True, "out_dir": str(out_dir)}

    def fake_pipeline(out_dir, args):
        captured["pipeline_backend"] = args.force_field_backend
        captured["charge_source"] = args.ligpargen_charge_source
        return {
            "success": True,
            "status": "complete",
            "forcefield_dir": str(out_dir / "generated_forcefield/LIGPARGEN_FULL.ff"),
            "stages": [],
        }

    def fake_dry2d(args):
        captured["dry2d_package"] = args.package_dir
        captured["execute_topology"] = args.execute_topology
        return 0

    monkeypatch.setattr(cli, "write_copolymer_input_package", fake_input)
    monkeypatch.setattr(cli, "_run_copolymer_input_auto_resp", fake_pipeline)
    monkeypatch.setattr(cli, "cmd_dry2d_build", fake_dry2d)
    args = cli.build_parser().parse_args(
        [
            "copolymer-input",
            "--name", "PE_LIGPARGEN_XLINK",
            "--CRU", "[*]CC[*]",
            "--branching-residue", "[*:1]C([*:3])C[*:2]",
            "--branching-index", "0",
            "--crosslinker", "[*:1]CC[*:2]",
            "--CU-charge", "0",
            "--chains", "4",
            "--cus-per-chain", "12",
            "--crosslinks", "2",
            "--force-field-backend", "ligpargen-full",
            "--ligpargen-charge-source", "resp",
            "--auto-dry2d",
            "--out-dir", str(package_dir),
        ]
    )

    assert args.func(args) == 0
    assert captured == {
        "input_backend": "ligpargen-full",
        "pipeline_backend": "ligpargen-full",
        "charge_source": "resp",
        "dry2d_package": str(package_dir),
        "execute_topology": True,
    }


def test_auto_dry2d_requires_target_scale(capsys) -> None:
    args = cli.build_parser().parse_args(
        [
            "copolymer-input",
            "--name",
            "PE",
            "--CRU",
            "[*]CC[*]",
            "--branching-residue",
            "[*:1]C([*:3])C[*:2]",
            "--branching-index",
            "0",
            "--crosslinker",
            "[*]CC[*]",
            "--CU-charge",
            "0",
            "--auto-dry2d",
            "--out-dir",
            "runs/pe",
        ]
    )

    assert args.func(args) == 2
    assert "--auto-dry2d requires" in capsys.readouterr().err


def test_boss_direct_rejects_boss_generated_charge_source_before_work(
    tmp_path: Path, capsys
) -> None:
    args = cli.build_parser().parse_args(
        [
            "copolymer-input",
            "--name", "PE_BOSS",
            "--CRU", "[*]CC[*]",
            "--CU-charge", "0",
            "--force-field-backend", "boss-direct",
            "--ligpargen-charge-source", "cm1a-lbcc",
            "--auto-resp",
            "--out-dir", str(tmp_path / "must_not_exist"),
        ]
    )

    assert args.func(args) == 2
    assert "requires --ligpargen-charge-source resp" in capsys.readouterr().err
    assert not (tmp_path / "must_not_exist").exists()


def test_standalone_boss_direct_routes_resp_required_without_ligpargen(
    tmp_path: Path, monkeypatch
) -> None:
    graph = (
        tmp_path
        / "cru_neighborhood_typing/ordinary_cru_neighborhood_typing_model_graph.json"
    )
    graph.parent.mkdir(parents=True)
    graph.write_text("{}\n", encoding="ascii")
    captured = {}

    def fake_generate(package_dir, **kwargs):
        captured.update(kwargs)
        return {
            "success": True,
            "production_ready": False,
            "backend": "boss-direct",
            "forcefield_dir": str(package_dir / "generated_forcefield/BOSS_DIRECT.ff"),
        }

    monkeypatch.setattr(cli, "generate_ligpargen_full_package", fake_generate)
    args = cli.build_parser().parse_args(
        [
            "copolymer-boss-direct-package",
            "--package-dir", str(tmp_path),
            "--bossdir", "/legal/local/boss",
        ]
    )

    assert args.func(args) == 0
    assert captured["force_field_backend"] == "boss-direct"
    assert captured["charge_model"] == "RESP-required"
    assert captured["bossdir"] == "/legal/local/boss"
