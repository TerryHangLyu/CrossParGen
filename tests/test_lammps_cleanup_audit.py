import importlib.util
from pathlib import Path
from types import SimpleNamespace

from crosspargen import pe_aromatic_cleanup


SCRIPT = Path(__file__).resolve().parents[1] / "scripts/run_make_dry_style_cleanup.py"
SPEC = importlib.util.spec_from_file_location("run_make_dry_style_cleanup", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def test_lammps_engine_health_requires_clean_completion_signals() -> None:
    clean = MODULE.lammps_engine_health(
        "LAMMPS (22 Jul 2025 - Update 4)\n"
        "Dangerous builds = 0\n"
        "Dangerous builds = 0\n"
        "Force max component initial, final = 10.0 1.25\n"
        "Total wall time: 0:12:34\n"
    )
    bad = MODULE.lammps_engine_health(
        "ERROR: Lost atoms: original 10 current 9\n"
        "ERROR: Bond atoms 1 2 missing\n"
        "Dangerous builds = 3\n"
        "Total wall time: 0:00:10\n"
    )

    assert clean["passed"] is True
    assert clean["lammps_version"] == "22 Jul 2025 - Update 4"
    assert clean["dangerous_builds_total"] == 0
    assert clean["final_force_max_kcal_mol_A"] == 1.25
    assert clean["total_wall_time"] == "0:12:34"
    assert bad["passed"] is False
    assert bad["lost_atoms_count"] == 1
    assert bad["missing_bond_atoms_count"] == 1
    assert bad["dangerous_builds_total"] == 3


def test_core_geometry_treats_local_improper_deviation_as_warning() -> None:
    qc = {
        "bond": {"missing_param_count": 0, "fail_count": 0},
        "angle": {"missing_params": 0, "fail_count": 0},
        "detect": {"piercing_count": 0},
        "planarity": {"failure_count": 20},
        "accepted_geometry": False,
    }

    assert MODULE.core_geometry_accepted(qc) is True
    qc["bond"]["fail_count"] = 1
    assert MODULE.core_geometry_accepted(qc) is False


def test_cpu_repair_lbfgs_is_explicitly_intermediate_double_cutoff() -> None:
    mdp = MODULE.CPU_REPAIR_LBFGS_MDP

    assert "coulombtype             = Cut-off" in mdp
    assert "vdwtype                 = Cut-off" in mdp
    assert "emtol                   = 400.0" in mdp
    assert "vdw-modifier            = Potential-shift-Verlet" in mdp
    assert "lj-pme-comb-rule" not in mdp
    assert "constraints             = none" in mdp
    assert "pbc                     = xyz" in mdp


def test_periodic_lammps_restart_is_inserted_once(tmp_path: Path) -> None:
    input_path = tmp_path / "soft_eq.input"
    input_path.write_text(
        "fix 1 all npt temp 1000 1000 100 iso 1 1 1000\n"
        "run            200000\n",
        encoding="utf-8",
    )

    assert MODULE.add_periodic_lammps_restart(input_path, 200000) is True
    assert MODULE.add_periodic_lammps_restart(input_path, 200000) is False
    text = input_path.read_text(encoding="utf-8")
    assert text.count("restart        10000 soft_restart.1 soft_restart.2") == 1
    assert text.index("restart") < text.index("run            200000")
    policy = MODULE.lammps_restart_policy(tmp_path)
    assert policy["enabled"] is True
    assert policy["interval_steps"] == 10000
    assert policy["configured_files"] == ["soft_restart.1", "soft_restart.2"]


def test_lammps_restart_policy_reports_disabled_for_old_input(tmp_path: Path) -> None:
    (tmp_path / "soft_eq.input").write_text("run 200000\n", encoding="utf-8")

    assert MODULE.lammps_restart_policy(tmp_path) == {
        "enabled": False,
        "interval_steps": None,
        "configured_files": [],
        "files": [],
    }


def test_stage_topology_companions_includes_itps_and_forcefield_dirs(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source"
    workdir = tmp_path / "workdir"
    source.mkdir()
    workdir.mkdir()
    topology = source / "topol.top"
    topology.write_text('#include "topol_chain_A.itp"\n', encoding="ascii")
    (source / "topol_chain_A.itp").write_text("[ moleculetype ]\n", encoding="ascii")
    (source / "posre_chain_A.itp").write_text("[ position_restraints ]\n", encoding="ascii")
    forcefield = source / "LOCAL.ff"
    forcefield.mkdir()
    (forcefield / "forcefield.itp").write_text("[ defaults ]\n", encoding="ascii")
    (source / "unrelated.log").write_text("ignore\n", encoding="ascii")

    staged = MODULE.stage_topology_companions(topology, workdir)

    assert (workdir / "topol_chain_A.itp").read_text(encoding="ascii") == "[ moleculetype ]\n"
    assert (workdir / "posre_chain_A.itp").is_file()
    assert (workdir / "LOCAL.ff").is_symlink()
    assert not (workdir / "unrelated.log").exists()
    assert {Path(item).name for item in staged} == {
        "LOCAL.ff",
        "posre_chain_A.itp",
        "topol_chain_A.itp",
    }


def test_bonded_geometry_topology_expands_per_chain_includes(tmp_path: Path) -> None:
    top = tmp_path / "topol.top"
    top.write_text(
        '#include "chain_A.itp"\n'
        '#include "chain_B.itp"\n'
        '[ system ]\ntest\n'
        '[ molecules ]\nCHAIN_A 1\nCHAIN_B 1\n',
        encoding="ascii",
    )
    template = (
        '[ moleculetype ]\n{name} 3\n'
        '[ atoms ]\n'
        '1 CT 1 RES C1 1 0.0 12.011\n'
        '2 HC 1 RES H1 1 0.0 1.008\n'
        '[ bonds ]\n1 2 1 0.109 1000\n'
    )
    (tmp_path / "chain_A.itp").write_text(
        template.format(name="CHAIN_A"), encoding="ascii"
    )
    (tmp_path / "chain_B.itp").write_text(
        template.format(name="CHAIN_B"), encoding="ascii"
    )

    expanded = tmp_path / "topol_qc_expanded.top"
    audit = MODULE.prepare_bonded_geometry_topology(top, expanded)
    atoms, bonds = MODULE.parse_topology(expanded)

    assert audit["mode"] == "molecule_templates_expanded_for_qc"
    assert audit["atom_count"] == 4
    assert audit["bond_count"] == 2
    assert [atom.atomid for atom in atoms] == [1, 2, 3, 4]
    assert bonds == [(1, 2), (3, 4)]


def test_auto_gpu_runtime_failure_retries_once_on_cpu(
    tmp_path: Path, monkeypatch
) -> None:
    (tmp_path / "intermol").mkdir()
    launches: list[str | None] = []
    returncodes = iter((17, 0))
    collected: dict[str, object] = {}

    def fake_launch(args, *, requested=None):
        del args
        launches.append(requested)
        selected = "gpu" if requested is None else requested
        return [f"lmp-{selected}"], {
            "requested": "auto" if requested is None else requested,
            "selected": selected,
            "accepted": True,
            "fallback_reason": None,
            "command_flags": [],
            "mpi_ranks": 1 if selected == "gpu" else 8,
        }

    def fake_run(command, cwd, log_path, env=None):
        del command, cwd, log_path, env
        return next(returncodes)

    def fake_collect(args, command, plan, returncode, mode):
        del args
        collected.update(
            command=command, plan=plan, returncode=returncode, mode=mode
        )
        return {"success": True, "phase": "test"}

    monkeypatch.setattr(MODULE, "_lammps_launch", fake_launch)
    monkeypatch.setattr(MODULE, "run_logged", fake_run)
    monkeypatch.setattr(MODULE, "_collect_lammps_output", fake_collect)
    args = SimpleNamespace(
        workdir=tmp_path,
        lammps_acceleration="auto",
    )

    result = MODULE.run_lammps(args)

    assert result["success"] is True
    assert launches == [None, "cpu"]
    assert collected["returncode"] == 0
    assert collected["plan"]["selected"] == "cpu"
    assert collected["plan"]["requested"] == "auto"
    assert collected["plan"]["fallback_reason"] == "gpu_runtime_returncode_17"
    assert [item["returncode"] for item in collected["plan"]["runtime_attempts"]] == [17, 0]


def test_lbfgs_does_not_report_gpu_use_when_gpu_was_not_requested(
    tmp_path: Path, monkeypatch
) -> None:
    def fake_run(command, cwd, log_path, env=None):
        del env
        log_path.write_text("GROMACS has GPU support\n", encoding="utf-8")
        if "mdrun" in command:
            (cwd / "cpu_repair.log").write_text(
                "GROMACS has GPU support\nMaximum force = 300.0\n",
                encoding="utf-8",
            )
        return 0

    monkeypatch.setattr(pe_aromatic_cleanup, "_run_logged", fake_run)
    _, audit = pe_aromatic_cleanup._run_lbfgs(
        tmp_path,
        "input.gro",
        "cpu_repair",
        "gmx",
        8,
        False,
        mdp_text=MODULE.CPU_REPAIR_LBFGS_MDP,
    )

    assert audit["lbfgs_ok"] is True
    assert audit["gpu_requested"] is False
    assert audit["gpu_used"] is False
