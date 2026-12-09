from pathlib import Path

import pytest

from crosspargen import cli


@pytest.mark.usefixtures("mock_build_cpu_topology")
@pytest.mark.parametrize(("count", "runner"), [
    ("1", "run_one_dry2d_system"), ("2", "run_generic_dry2d_candidate_set"),
])
def test_dry2d_cli_passes_strict_custom_window(monkeypatch, tmp_path, count, runner):
    captured = {}

    def fake_run(*args, **kwargs):
        captured.update(kwargs)
        return {"accepted": True, "candidate_count_attempted": 1}

    monkeypatch.setattr(cli, runner, fake_run)
    assert cli.main([
        "dry2d-build", "--package-dir", str(tmp_path / "chemistry"),
        "--run-dir", str(tmp_path / "run"), "--chains", "7", "--cus-per-chain", "150",
        "--crosslinks", "98", "--candidate-count", count,
        "--selector-distance-policy", "strict-window", "--selector-distance-window-a", "10", "65",
    ]) == 0
    assert captured["selector_distance_policy"] == "strict-window"
    assert captured["selector_distance_window_A"] == (10.0, 65.0)


@pytest.mark.parametrize("options", [
    ["--selector-distance-window-a", "65", "10"],
    ["--selector-distance-window-a", "10", "nan"],
    ["--selector-distance-policy", "topology-only", "--selector-distance-window-a", "10", "65"],
])
def test_dry2d_cli_rejects_invalid_window_before_build(tmp_path, capsys, options):
    run_dir = tmp_path / "run"
    assert cli.main([
        "dry2d-build", "--package-dir", str(tmp_path / "chemistry"),
        "--run-dir", str(run_dir), *options,
    ]) == 2
    assert "invalid_input:" in capsys.readouterr().err
    assert not run_dir.exists()


@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_dry2d_cli_reports_structured_candidate_failure(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(cli, "run_generic_dry2d_candidate_set", lambda **kwargs: {
        "accepted": False,
        "candidate_count_attempted": 2,
        "candidate_set_selection": {
            "primary_candidate_failure": {
                "primary_failure_code": "solver_timeout",
                "primary_failure_message": "selector time limit reached",
            },
        },
    })
    assert cli.main([
        "dry2d-build", "--package-dir", str(tmp_path / "chemistry"),
        "--run-dir", str(tmp_path / "run"), "--chains", "7", "--cus-per-chain", "150",
        "--crosslinks", "98", "--candidate-count", "2",
    ]) == 2
    assert "first candidate failure (solver_timeout)" in capsys.readouterr().err


@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_dry2d_cli_passes_adaptive_annealing_options(
    monkeypatch, tmp_path: Path
) -> None:
    captured = {}

    def fake_run_one(system, **kwargs):
        captured["system"] = system
        captured.update(kwargs)
        return {"accepted": True}

    monkeypatch.setattr(cli, "run_one_dry2d_system", fake_run_one)
    package_dir = tmp_path / "chemistry"
    run_dir = tmp_path / "run"
    args = cli.build_parser().parse_args(
        [
            "dry2d-build",
            "--package-dir",
            str(package_dir),
            "--run-dir",
            str(run_dir),
            "--system-label",
            "TEST",
            "--chains",
            "10",
            "--cus-per-chain",
            "150",
            "--crosslinks",
            "120",
            "--candidate-count",
            "1",
            "--execute-formal-annealing",
            "--anneal-until-energy-saturated",
            "--annealing-min-cycles",
            "4",
            "--annealing-max-cycles",
            "12",
            "--annealing-patience",
            "3",
            "--annealing-energy-tolerance-per-atom",
            "0.002",
            "--annealing-pressure-bar",
            "80",
            "--annealing-high-temperature",
            "1400",
            "--annealing-ntomp",
            "16",
            "--annealing-maxh-per-segment",
            "0.05",
            "--uniformity-report-only",
        ]
    )

    assert args.func(args) == 0
    assert captured["anneal_until_energy_saturated"] is True
    assert captured["annealing_energy_search_options"] == {
        "completed_cycles": 2,
        "min_cycles": 4,
        "max_cycles": 12,
        "patience": 3,
        "energy_tolerance_per_atom": 0.002,
        "pressure_bar": 80.0,
        "high_temperature_k": 1400.0,
        "ntomp": 16,
        "maxh_per_segment": 0.05,
    }
    assert captured["uniformity_report_only"] is True
    assert captured["gromacs_ntomp"] == 16
    assert captured["lammps_ranks"] == 8
    assert captured["runtime_resource_options"]["gromacs_resource_source"] == (
        "cli:annealing_ntomp_legacy_alias"
    )


@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_dry2d_cli_passes_independent_resource_options(
    monkeypatch, tmp_path: Path
) -> None:
    captured = {}

    def fake_run_one(system, **kwargs):
        captured["system"] = system
        captured.update(kwargs)
        return {"accepted": True}

    monkeypatch.setattr(cli, "run_one_dry2d_system", fake_run_one)
    args = cli.build_parser().parse_args(
        [
            "dry2d-build",
            "--package-dir",
            str(tmp_path / "chemistry"),
            "--run-dir",
            str(tmp_path / "run"),
            "--chains",
            "10",
            "--cus-per-chain",
            "150",
            "--crosslinks",
            "120",
            "--candidate-count",
            "1",
            "--gromacs-ntomp",
            "12",
            "--lammps-ranks",
            "12",
        ]
    )

    assert args.func(args) == 0
    assert captured["gromacs_ntomp"] == 12
    assert captured["lammps_ranks"] == 12
    resources = captured["runtime_resource_options"]
    assert resources["requested_gromacs_ntomp"] == 12
    assert resources["requested_lammps_ranks"] == 12
    assert resources["gromacs_ntmpi"] == 1


def test_dry2d_cli_rejects_conflicting_gromacs_aliases(tmp_path: Path) -> None:
    args = cli.build_parser().parse_args(
        [
            "dry2d-build",
            "--package-dir",
            str(tmp_path / "chemistry"),
            "--run-dir",
            str(tmp_path / "run"),
            "--chains",
            "10",
            "--cus-per-chain",
            "150",
            "--crosslinks",
            "120",
            "--gromacs-ntomp",
            "12",
            "--annealing-ntomp",
            "8",
        ]
    )

    assert args.func(args) == 2


@pytest.mark.usefixtures("mock_build_cpu_topology")
def test_bulk3d_cli_passes_independent_resource_options(
    monkeypatch, tmp_path: Path
) -> None:
    captured = {}
    package = tmp_path / "chemistry"
    package.mkdir()
    (package / "normalized_chemical_input.json").write_text(
        '{"ordered_CU":[{}],"branching_indices":[0]}\n', encoding="ascii"
    )

    def fake_run_one(system, **kwargs):
        captured["system"] = system
        captured.update(kwargs)
        return {"accepted": True}

    monkeypatch.setattr(cli, "run_one_dry2d_system", fake_run_one)
    args = cli.build_parser().parse_args(
        [
            "bulk3d-build",
            "--package-dir",
            str(tmp_path / "chemistry"),
            "--run-dir",
            str(tmp_path / "run"),
            "--chains",
            "20",
            "--cus-per-chain",
            "150",
            "--crosslinks",
            "240",
            "--box-nm",
            "20",
            "20",
            "20",
            "--gromacs-ntomp",
            "12",
            "--lammps-ranks",
            "12",
        ]
    )

    assert args.func(args) == 0
    assert captured["geometry_mode"] == "periodic_3d_bulk"
    assert captured["gromacs_ntomp"] == 12
    assert captured["lammps_ranks"] == 12


def test_dry2d_cli_requires_formal_annealing_for_adaptive_stage(
    monkeypatch, tmp_path: Path
) -> None:
    called = False

    def fake_run_one(*args, **kwargs):
        nonlocal called
        called = True
        return {"accepted": True}

    monkeypatch.setattr(cli, "run_one_dry2d_system", fake_run_one)
    args = cli.build_parser().parse_args(
        [
            "dry2d-build",
            "--package-dir",
            str(tmp_path / "chemistry"),
            "--run-dir",
            str(tmp_path / "run"),
            "--chains",
            "10",
            "--cus-per-chain",
            "150",
            "--crosslinks",
            "120",
            "--candidate-count",
            "1",
            "--anneal-until-energy-saturated",
        ]
    )

    assert args.func(args) == 2
    assert called is False
