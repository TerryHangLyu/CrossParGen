from pathlib import Path

from crosspargen.annealing_energy_search import (
    _is_high_temperature_2fs_phase,
    _is_safe_timestep_reduction,
    _normalized_scientific_configuration,
    _prior_high_temperature_2fs_failure,
    classify_energy_improvement,
    parse_em_energy,
    write_annealing_cycle_mdps,
)


def test_parse_converged_em_energy(tmp_path: Path) -> None:
    log = tmp_path / "em.log"
    log.write_text(
        "Steepest Descents converged to Fmax < 500 in 575 steps\n"
        "Potential Energy  = -4.4956178e+05\n"
        "Maximum force     =  4.4033188e+02 on atom 5796\n",
        encoding="utf-8",
    )
    result = parse_em_energy(log)
    assert result["accepted"] is True
    assert result["potential_energy_kj_mol"] == -449561.78
    assert result["maximum_force_kj_mol_nm"] == 440.33188


def test_energy_improvement_uses_per_atom_tolerance() -> None:
    result = classify_energy_improvement(
        -100_030.0,
        -100_000.0,
        atom_count=25_000,
        tolerance_per_atom=0.001,
    )
    assert result["tolerance_total_kj_mol"] == 25.0
    assert result["significant_improvement"] is True
    assert result["updated_best_energy_kj_mol"] == -100_030.0

    result = classify_energy_improvement(
        -100_020.0,
        -100_000.0,
        atom_count=25_000,
        tolerance_per_atom=0.001,
    )
    assert result["significant_improvement"] is False
    assert result["updated_best_energy_kj_mol"] == -100_000.0


def test_cycle_mdps_use_two_fs_only_for_300k_hold(tmp_path: Path) -> None:
    phases = write_annealing_cycle_mdps(tmp_path)
    assert [row["dt_fs"] for row in phases] == [1.0, 1.0, 1.0, 2.0]
    assert [row["duration_ns"] for row in phases] == [2.0, 1.0, 2.0, 1.0]

    heat = (tmp_path / "phase_01_heat.mdp").read_text(encoding="utf-8")
    high_hold = (tmp_path / "phase_02_high_hold.mdp").read_text(encoding="utf-8")
    cool = (tmp_path / "phase_03_cool.mdp").read_text(encoding="utf-8")
    low_hold = (tmp_path / "phase_04_300k_hold.mdp").read_text(encoding="utf-8")
    assert "dt                      = 0.001" in heat
    assert "nsteps                  = 2000000" in heat
    assert "annealing-temp          = 300 1500" in heat
    assert "dt                      = 0.001" in high_hold
    assert "nsteps                  = 1000000" in high_hold
    assert "ref_t                   = 1500" in high_hold
    assert "annealing               = no" in high_hold
    assert "dt                      = 0.001" in cool
    assert "annealing-temp          = 1500 300" in cool
    assert "dt                      = 0.002" in low_hold
    assert "nsteps                  = 500000" in low_hold
    assert "ref_t                   = 300" in low_hold
    for text in (heat, high_hold, cool, low_hold):
        assert "pcoupl                  = C-rescale" in text
        assert "continuation            = yes" in text
        assert "gen_vel                 = no" in text


def test_first_cycle_can_initialize_velocities_without_checkpoint(
    tmp_path: Path,
) -> None:
    write_annealing_cycle_mdps(tmp_path, initialize_velocities=True)

    heat = (tmp_path / "phase_01_heat.mdp").read_text(encoding="utf-8")
    high_hold = (tmp_path / "phase_02_high_hold.mdp").read_text(encoding="utf-8")
    assert "continuation            = no" in heat
    assert "gen_vel                 = yes" in heat
    assert "gen_temp                = 300" in heat
    assert "continuation            = yes" in high_hold
    assert "gen_vel                 = no" in high_hold


def test_high_temperature_two_fs_fallback_is_phase_specific(tmp_path: Path) -> None:
    high_phase = {
        "dt_fs": 2.0,
        "start_temperature_k": 1500.0,
        "end_temperature_k": 1500.0,
    }
    low_phase = {
        "dt_fs": 2.0,
        "start_temperature_k": 300.0,
        "end_temperature_k": 300.0,
    }
    assert _is_high_temperature_2fs_phase(high_phase, high_temperature_k=1500.0)
    assert not _is_high_temperature_2fs_phase(low_phase, high_temperature_k=1500.0)

    failure = tmp_path / "phase_02_high_hold_segment0001_mdrun.stdout"
    failure.write_text("Freeing failed. CUDA error #700\n", encoding="utf-8")
    evidence = _prior_high_temperature_2fs_failure(tmp_path, "phase_02_high_hold")
    assert evidence == "cuda_illegal_memory_access:phase_02_high_hold_segment0001_mdrun.stdout"


def test_only_failed_schedule_timestep_reduction_is_safe_to_resume() -> None:
    common = {
        "source": "same",
        "phase_schedule": [],
        "gromacs": {
            "available": True,
            "executable": "/managed/bin/gmx",
            "origin": "environment:CROSSPARGEN_GMX",
            "requested": None,
            "active_environment_prefix": "/session/one",
        },
    }
    previous = {
        **common,
        "gromacs": {**common["gromacs"]},
        "phase_schedule": [
            {"name": "heat", "dt_fs": 1.0, "duration_ns": 2.0},
            {"name": "hold", "dt_fs": 2.0, "duration_ns": 1.0},
        ],
    }
    current = {
        **common,
        "gromacs": {**common["gromacs"]},
        "phase_schedule": [
            {"name": "heat", "dt_fs": 1.0, "duration_ns": 2.0},
            {"name": "hold", "dt_fs": 1.0, "duration_ns": 1.0},
        ],
    }
    current["gromacs"]["active_environment_prefix"] = "/session/two"
    assert _is_safe_timestep_reduction(previous, current)
    current["source"] = "different"
    assert not _is_safe_timestep_reduction(previous, current)


def test_runtime_environment_prefix_is_not_scientific_configuration() -> None:
    first = {
        "topology_sha256": "same",
        "gromacs": {
            "available": True,
            "executable": "/managed/bin/gmx",
            "origin": "environment:CROSSPARGEN_GMX",
            "requested": None,
            "active_environment_prefix": "/base",
            "attempts": ["first discovery trace"],
        },
    }
    second = {
        "topology_sha256": "same",
        "gromacs": {
            "available": True,
            "executable": "/managed/bin/gmx",
            "origin": "environment:CROSSPARGEN_GMX",
            "requested": None,
            "active_environment_prefix": "/crosspargen-gpu",
            "attempts": ["second discovery trace"],
        },
    }
    assert _normalized_scientific_configuration(first) == _normalized_scientific_configuration(second)
    second["gromacs"]["executable"] = "/different/bin/gmx"
    assert _normalized_scientific_configuration(first) != _normalized_scientific_configuration(second)


def test_gromacs_discovery_origin_is_not_scientific_configuration() -> None:
    environment_discovery = {
        "gromacs": {
            "available": True,
            "executable": "/managed/bin/gmx",
            "origin": "environment:CROSSPARGEN_GMX",
            "requested": None,
        }
    }
    explicit_discovery = {
        "gromacs": {
            "available": True,
            "executable": "/managed/bin/gmx",
            "origin": "explicit_request",
            "requested": "/managed/bin/gmx",
        }
    }
    assert _normalized_scientific_configuration(
        environment_discovery
    ) == _normalized_scientific_configuration(explicit_discovery)
