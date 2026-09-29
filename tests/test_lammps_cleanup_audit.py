import os
from pathlib import Path
import shutil
import sys
import time
from types import SimpleNamespace

import pytest

from crosspargen import pe_aromatic_cleanup
from crosspargen import make_dry_cleanup as MODULE
from crosspargen import lammps_mpi_affinity as AFFINITY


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


def test_auto_gpu_runtime_failure_is_not_retried_on_cpu(
    tmp_path: Path, monkeypatch
) -> None:
    (tmp_path / "intermol").mkdir()
    launches: list[str | None] = []
    collected: dict[str, object] = {}

    def fake_launch(args, *, requested=None):
        del args
        launches.append(requested)
        assert requested is None
        return ["lmp-gpu"], {
            "requested": "auto",
            "selected": "gpu",
            "accepted": True,
            "fallback_reason": None,
            "command_flags": [],
            "mpi_ranks": 1,
        }

    def fake_run(command, cwd, log_path, env=None):
        del command, cwd, log_path, env
        return 17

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
    assert launches == [None]
    assert collected["returncode"] == 17
    assert collected["plan"]["selected"] == "gpu"
    assert collected["plan"]["requested"] == "auto"
    assert collected["plan"]["fallback_reason"] is None
    assert [item["returncode"] for item in collected["plan"]["runtime_attempts"]] == [17]


def test_lammps_stage_environment_removes_outer_openmp_binding(
    tmp_path: Path,
) -> None:
    base = {
        "OMP_NUM_THREADS": "12",
        "OMP_PROC_BIND": "close",
        "OMP_PLACES": "cores",
        "OPENBLAS_NUM_THREADS": "12",
        "UNCHANGED": "yes",
    }
    plan = {
        "required": True,
        "rank_count": 2,
        "selected_cpu_ids": [4, 6],
    }

    env = MODULE.lammps_stage_environment(
        base,
        affinity_plan=plan,
        affinity_dir=tmp_path / "affinity",
    )

    assert env["OMP_NUM_THREADS"] == "1"
    assert env["OPENBLAS_NUM_THREADS"] == "1"
    assert "OMP_PROC_BIND" not in env
    assert "OMP_PLACES" not in env
    assert env["CROSSPARGEN_LAMMPS_CPU_IDS"] == "4,6"
    assert env["UNCHANGED"] == "yes"
    assert base["OMP_NUM_THREADS"] == "12"
    assert base["OMP_PROC_BIND"] == "close"


def test_lammps_cpu_affinity_plan_uses_distinct_reserved_physical_cores(
    monkeypatch,
) -> None:
    monkeypatch.setattr(
        AFFINITY.os,
        "sched_getaffinity",
        lambda pid: {12, 13, 14, 15},
    )
    monkeypatch.setattr(AFFINITY, "physical_core_key", lambda cpu: (0, cpu))
    monkeypatch.setenv("CPU_CORES", "12-15")
    monkeypatch.delenv("CROSSPARGEN_CPU_IDS", raising=False)

    plan = AFFINITY.plan_lammps_cpu_affinity(3)

    assert plan["selection_source"] == "CPU_CORES_list"
    assert plan["selected_cpu_ids"] == [12, 13, 14]
    assert len({tuple(item) for item in plan["selected_physical_cores"]}) == 3


def test_local_mpi_slot_host_prefers_slurm_node_name(monkeypatch) -> None:
    monkeypatch.setenv("SLURMD_NODENAME", "v006")

    host, source = AFFINITY.local_mpi_slot_host()

    assert host == "v006"
    assert source == "SLURMD_NODENAME"


def test_local_mpi_slot_host_rejects_slot_syntax(monkeypatch) -> None:
    monkeypatch.setenv("SLURMD_NODENAME", "v006:8")

    with pytest.raises(RuntimeError, match="Invalid local MPI slot host"):
        AFFINITY.local_mpi_slot_host()


def test_lammps_cpu_launch_uses_rank_wrapper_without_oversubscribe(
    monkeypatch,
) -> None:
    monkeypatch.delenv("SLURMD_NODENAME", raising=False)
    monkeypatch.setattr(MODULE, "probe_lammps_acceleration", lambda *args, **kwargs: {})
    monkeypatch.setattr(
        MODULE,
        "select_lammps_acceleration",
        lambda *args, **kwargs: {
            "accepted": True,
            "selected": "cpu",
            "command_flags": [],
            "mpi_ranks": 8,
            "blocker": None,
        },
    )
    monkeypatch.setattr(
        AFFINITY,
        "plan_lammps_cpu_affinity",
        lambda ranks: {
            "required": True,
            "rank_count": ranks,
            "selected_cpu_ids": list(range(8)),
        },
    )
    args = SimpleNamespace(
        lammps="/opt/lmp",
        mpiexec="/opt/mpirun",
        lammps_acceleration="cpu",
        lammps_ranks=8,
        lammps_gpu_id=0,
    )

    command, plan = MODULE._lammps_launch(args)

    assert "OVERSUBSCRIBE" not in command
    host, _ = AFFINITY.local_mpi_slot_host()
    assert command[:9] == [
        "/opt/mpirun", "--host", f"{host}:8", "--bind-to", "none",
        "--map-by", "slot", "-n", "8",
    ]
    assert str(Path(MODULE.__file__).with_name("lammps_rank_affinity.py")) in command
    assert plan["cpu_affinity_plan"]["selected_cpu_ids"] == list(range(8))
    slot_contract = plan["cpu_affinity_plan"]["mpi_slot_contract"]
    assert slot_contract["mode"] == "explicit_single_node_slots"
    assert slot_contract["host"] == host
    assert slot_contract["declared_slots"] == 8
    assert "cpus-per-task" in slot_contract["reason"]
    assert slot_contract["slurm_ras_excluded"] is False


def test_lammps_cpu_launch_excludes_slurm_ras_after_core_validation(
    monkeypatch,
) -> None:
    monkeypatch.setenv("SLURMD_NODENAME", "v006")
    monkeypatch.setattr(
        AFFINITY,
        "plan_lammps_cpu_affinity",
        lambda ranks: {
            "required": True,
            "rank_count": ranks,
            "selected_cpu_ids": list(range(ranks)),
        },
    )

    command, plan = AFFINITY.build_lammps_cpu_mpi_command(
        "/opt/mpirun",
        8,
        ["/opt/lmp", "-in", "soft.input"],
    )

    assert command[:12] == [
        "/opt/mpirun", "--mca", "ras", "^slurm", "--host", "v006:8",
        "--bind-to", "none", "--map-by", "slot", "-n", "8",
    ]
    assert "OVERSUBSCRIBE" not in command
    assert plan["mpi_slot_contract"] == {
        "mode": "explicit_single_node_slots",
        "host": "v006",
        "host_source": "SLURMD_NODENAME",
        "declared_slots": 8,
        "slurm_ras_excluded": True,
        "reason": (
            "Slurm cpus-per-task reserves cores but Open MPI may expose only "
            "ntasks-per-node slots; on a Slurm compute node its RAS slot "
            "inference is excluded and local slots are declared only after "
            "affinity planning verifies distinct physical cores"
        ),
    }


def test_lammps_cpu_launch_honors_twelve_rank_request(monkeypatch) -> None:
    monkeypatch.setattr(MODULE, "probe_lammps_acceleration", lambda *args, **kwargs: {})

    def fake_select(
        _requested,
        _capabilities,
        *,
        cpu_ranks,
        gpu_ranks,
        kokkos_threads,
        gpu_id,
    ):
        assert cpu_ranks == 12
        assert gpu_ranks == 1
        assert kokkos_threads == 1
        assert gpu_id == 0
        return {
            "accepted": True,
            "selected": "cpu",
            "command_flags": [],
            "mpi_ranks": cpu_ranks,
            "blocker": None,
        }

    monkeypatch.setattr(MODULE, "select_lammps_acceleration", fake_select)
    monkeypatch.setattr(
        AFFINITY,
        "plan_lammps_cpu_affinity",
        lambda ranks: {
            "required": True,
            "rank_count": ranks,
            "selected_cpu_ids": list(range(20, 32)),
        },
    )
    args = SimpleNamespace(
        lammps="/opt/lmp",
        mpiexec="/opt/mpirun",
        lammps_acceleration="cpu",
        lammps_ranks=12,
        lammps_gpu_id=0,
    )

    command, plan = MODULE._lammps_launch(args)

    assert command[command.index("-n") + 1] == "12"
    assert plan["mpi_ranks"] == 12
    assert plan["cpu_affinity_plan"]["selected_cpu_ids"] == list(range(20, 32))


def test_explicit_cpu_launch_accepts_cuda_linked_lammps(monkeypatch) -> None:
    monkeypatch.setattr(
        MODULE,
        "probe_lammps_acceleration",
        lambda *args, **kwargs: {
            "soft_style": True,
            "cuda_linked": True,
            "gpu_soft_usable": False,
            "kokkos_soft_usable": False,
            "visible_gpu_count": 0,
        },
    )
    monkeypatch.setattr(
        AFFINITY,
        "plan_lammps_cpu_affinity",
        lambda ranks: {
            "required": True,
            "rank_count": ranks,
            "selected_cpu_ids": list(range(ranks)),
        },
    )
    args = SimpleNamespace(
        lammps="/opt/cuda/bin/lmp",
        lammps_cpu=None,
        mpiexec="/opt/cuda/bin/mpiexec",
        lammps_acceleration="cpu",
        lammps_ranks=12,
        lammps_gpu_ranks=1,
        lammps_kokkos_threads=1,
        lammps_gpu_id=0,
        lammps_gpu_architecture="sm_89",
    )

    command, plan = MODULE._lammps_launch(args)

    assert plan["accepted"] is True
    assert plan["selected"] == "cpu"
    assert plan["command_flags"] == []
    assert command[-3:] == ["/opt/cuda/bin/lmp", "-in", "soft_eq.input"]


def test_threaded_kokkos_affinity_uses_one_rank_and_all_reserved_cores(
    monkeypatch,
) -> None:
    cpus = list(range(20, 32))
    monkeypatch.setattr(
        AFFINITY,
        "plan_lammps_kokkos_thread_affinity",
        lambda threads: {
            "mode": "kokkos_single_gpu_threaded",
            "required": True,
            "rank_count": 1,
            "threads_per_rank": threads,
            "selected_cpu_ids": cpus,
        },
    )

    command, plan = AFFINITY.build_lammps_kokkos_threaded_command(
        "/opt/mpiexec", 12, ["/opt/lmp", "-k", "on", "g", "1", "t", "12"]
    )
    env = AFFINITY.lammps_stage_environment(
        {"OMP_PROC_BIND": "close", "OMP_PLACES": "threads"},
        affinity_plan=plan,
        affinity_dir=None,
    )

    assert command[command.index("-n") + 1] == "1"
    assert plan["selected_cpu_ids"] == cpus
    assert env["OMP_NUM_THREADS"] == "12"
    assert env["OMP_PROC_BIND"] == "spread"
    assert env["OMP_PLACES"] == "cores"
    assert env["CROSSPARGEN_LAMMPS_CPU_IDS"] == ",".join(map(str, cpus))


def _rank_record(rank: int, cpu_id: int) -> dict[str, object]:
    return {
        "global_rank": rank,
        "local_rank": rank,
        "pid": -1,
        "selected_cpu": cpu_id,
        "cpus_allowed": [cpu_id],
        "omp_num_threads": "1",
        "omp_proc_bind": None,
        "omp_places": None,
    }


def test_runtime_rank_affinity_audit_accepts_one_rank_per_core(monkeypatch) -> None:
    monkeypatch.setattr(AFFINITY, "physical_core_key", lambda cpu: (0, cpu))
    plan = {
        "required": True,
        "rank_count": 8,
        "selected_cpu_ids": list(range(12, 20)),
    }

    audit = AFFINITY.runtime_rank_affinity_audit(
        [_rank_record(rank, 12 + rank) for rank in range(8)],
        plan,
    )

    assert audit["accepted"] is True
    assert audit["distinct_cpu_count"] == 8
    assert audit["distinct_physical_core_count"] == 8


def test_runtime_rank_affinity_audit_rejects_single_cpu_collapse(monkeypatch) -> None:
    monkeypatch.setattr(AFFINITY, "physical_core_key", lambda cpu: (0, cpu))
    plan = {
        "required": True,
        "rank_count": 8,
        "selected_cpu_ids": list(range(8)),
    }

    audit = AFFINITY.runtime_rank_affinity_audit(
        [_rank_record(rank, 0) for rank in range(8)],
        plan,
    )

    assert audit["accepted"] is False
    assert audit["distinct_cpu_count"] == 1
    assert any("distinct CPUs" in failure for failure in audit["failures"])


def test_explicit_cpu_uses_stage_local_cuda_mpi_isolation_environment(
    tmp_path: Path, monkeypatch
) -> None:
    (tmp_path / "intermol").mkdir()
    launches: list[str | None] = []
    observed: list[dict[str, object]] = []
    collected: dict[str, object] = {}

    def fake_launch(args, *, requested=None):
        assert args.lammps_ranks == 12
        launches.append(requested)
        assert requested is None
        affinity = {
            "required": True,
            "rank_count": 12,
            "selected_cpu_ids": list(range(20, 32)),
        }
        return ["lmp-cpu"], {
            "requested": "cpu",
            "selected": "cpu",
            "accepted": True,
            "fallback_reason": None,
            "command_flags": [],
            "mpi_ranks": args.lammps_ranks,
            "cpu_affinity_plan": affinity,
        }

    def fake_run(command, cwd, log, env, affinity_plan, affinity_dir):
        del cwd, log
        observed.append(
            {
                "command": command,
                "env": env,
                "affinity_plan": affinity_plan,
                "affinity_dir": affinity_dir,
            }
        )
        return 0, {
            "accepted": True,
            "required": True,
            "distinct_cpu_count": 8,
        }

    def fake_collect(args, command, plan, returncode, mode):
        del args, command, returncode, mode
        collected["plan"] = plan
        return {"success": True}

    monkeypatch.setattr(MODULE, "_lammps_launch", fake_launch)
    monkeypatch.setattr(MODULE, "run_lammps_logged", fake_run)
    monkeypatch.setattr(MODULE, "_collect_lammps_output", fake_collect)
    monkeypatch.setenv("OMP_NUM_THREADS", "12")
    monkeypatch.setenv("OMP_PROC_BIND", "close")
    monkeypatch.setenv("OMP_PLACES", "cores")
    args = SimpleNamespace(
        workdir=tmp_path,
        lammps_acceleration="cpu",
        lammps_ranks=12,
    )

    assert MODULE.run_lammps(args)["success"] is True
    assert launches == [None]
    cpu_attempt = observed[0]
    assert cpu_attempt["env"]["OMP_NUM_THREADS"] == "1"
    assert "OMP_PROC_BIND" not in cpu_attempt["env"]
    assert "OMP_PLACES" not in cpu_attempt["env"]
    assert cpu_attempt["env"]["CUDA_VISIBLE_DEVICES"] == ""
    assert cpu_attempt["env"]["OMPI_MCA_opal_cuda_support"] == "0"
    assert cpu_attempt["env"]["OMPI_MCA_btl"] == "^smcuda"
    assert cpu_attempt["env"]["UCX_TLS"] == "^cuda"
    assert cpu_attempt["env"]["CROSSPARGEN_LAMMPS_CPU_IDS"] == ",".join(
        str(cpu) for cpu in range(20, 32)
    )
    assert os.environ["OMP_PROC_BIND"] == "close"
    assert collected["plan"]["runtime_affinity_audit"]["accepted"] is True
    runtime_attempt = collected["plan"]["runtime_attempts"][0]
    assert runtime_attempt["cpu_isolation_policy"] == (
        MODULE.CPU_LAMMPS_ISOLATION_POLICY_VERSION
    )
    assert runtime_attempt["stage_environment"] == {
        "CUDA_VISIBLE_DEVICES": "",
        "OMPI_MCA_opal_cuda_support": "0",
        "OMPI_MCA_btl": "^smcuda",
        "UCX_TLS": "^cuda",
    }


def test_explicit_cpu_run_rejects_failed_runtime_affinity(
    tmp_path: Path, monkeypatch
) -> None:
    (tmp_path / "intermol").mkdir()
    affinity_plan = {
        "required": True,
        "rank_count": 8,
        "selected_cpu_ids": list(range(8)),
    }
    monkeypatch.setattr(
        MODULE,
        "_lammps_launch",
        lambda args, requested=None: (
            ["mpirun", "lmp"],
            {
                "requested": "cpu",
                "selected": "cpu",
                "accepted": True,
                "fallback_reason": None,
                "command_flags": [],
                "mpi_ranks": 8,
                "cpu_affinity_plan": affinity_plan,
            },
        ),
    )
    monkeypatch.setattr(
        MODULE,
        "run_lammps_logged",
        lambda *args, **kwargs: (
            AFFINITY.AFFINITY_FAILURE_RETURN_CODE,
            {
                "required": True,
                "accepted": False,
                "failures": ["MPI ranks cover only 1 distinct CPUs"],
            },
        ),
    )
    args = SimpleNamespace(workdir=tmp_path, lammps_acceleration="cpu")

    with pytest.raises(RuntimeError, match="affinity validation failed"):
        MODULE.run_lammps(args)

    audit = MODULE.json.loads(
        (tmp_path / "lammps_rank_affinity_audit.json").read_text(encoding="utf-8")
    )
    assert audit["success"] is False
    assert audit["attempts"][0]["returncode"] == 97


@pytest.mark.skipif(
    os.environ.get("CROSSPARGEN_RUN_MPI_AFFINITY_TEST") != "1",
    reason="set CROSSPARGEN_RUN_MPI_AFFINITY_TEST=1 for the Open MPI integration test",
)
def test_openmpi_rank_wrapper_pins_twelve_distinct_cores(tmp_path: Path) -> None:
    mpirun = shutil.which("mpirun")
    if mpirun is None:
        pytest.skip("mpirun is unavailable")
    plan = AFFINITY.plan_lammps_cpu_affinity(12)
    audit_dir = tmp_path / "rank_affinity"
    env = MODULE.lammps_stage_environment(
        os.environ.copy(),
        affinity_plan=plan,
        affinity_dir=audit_dir,
    )
    command = [
        mpirun,
        "--host", f"{AFFINITY.local_mpi_slot_host()[0]}:12",
        "--bind-to", "none",
        "--map-by", "slot",
        "-n", "12",
        sys.executable,
        str(Path(MODULE.__file__).with_name("lammps_rank_affinity.py")),
        "/bin/sleep", "2",
    ]

    returncode, audit = MODULE.run_lammps_logged(
        command,
        tmp_path,
        tmp_path / "mpi.stdout",
        env,
        plan,
        audit_dir,
        timeout_s=15.0,
    )

    assert returncode == 0
    assert audit["accepted"] is True
    assert audit["distinct_cpu_count"] == 12
    assert set(audit["observed_cpu_ids"]) <= set(plan["candidate_cpu_ids"])


@pytest.mark.skipif(
    os.environ.get("CROSSPARGEN_RUN_MPI_AFFINITY_TEST") != "1",
    reason="set CROSSPARGEN_RUN_MPI_AFFINITY_TEST=1 for the LAMMPS MPI integration test",
)
def test_real_lammps_keeps_twelve_rank_affinities(tmp_path: Path) -> None:
    mpirun = shutil.which("mpirun")
    lammps = shutil.which("lmp")
    if mpirun is None or lammps is None:
        pytest.skip("mpirun or lmp is unavailable")
    input_path = tmp_path / "affinity.input"
    input_path.write_text(
        "units lj\n"
        "atom_style atomic\n"
        "boundary p p p\n"
        "region box block 0 4 0 4 0 4\n"
        "create_box 1 box\n"
        "create_atoms 1 single 2 2 2\n"
        "mass 1 1\n"
        "pair_style zero 1.0\n"
        "pair_coeff * *\n"
        "run 0\n"
        "shell sleep 2\n",
        encoding="ascii",
    )
    plan = AFFINITY.plan_lammps_cpu_affinity(12)
    audit_dir = tmp_path / "lammps_rank_affinity"
    env = MODULE.lammps_stage_environment(
        os.environ.copy(),
        affinity_plan=plan,
        affinity_dir=audit_dir,
    )
    command = [
        mpirun,
        "--host", f"{AFFINITY.local_mpi_slot_host()[0]}:12",
        "--bind-to", "none",
        "--map-by", "slot",
        "-n", "12",
        sys.executable,
        str(Path(MODULE.__file__).with_name("lammps_rank_affinity.py")),
        lammps, "-in", str(input_path),
    ]

    returncode, audit = MODULE.run_lammps_logged(
        command,
        tmp_path,
        tmp_path / "lammps.stdout",
        env,
        plan,
        audit_dir,
        timeout_s=15.0,
    )

    assert returncode == 0
    assert audit["accepted"] is True
    assert audit["distinct_cpu_count"] == 12
    assert all(
        record["live_cpus_allowed"] == [record["selected_cpu"]]
        for record in audit["records"]
    )


@pytest.mark.skipif(
    os.environ.get("CROSSPARGEN_RUN_MPI_AFFINITY_TEST") != "1",
    reason="set CROSSPARGEN_RUN_MPI_AFFINITY_TEST=1 for the MPI failure-path test",
)
def test_openmpi_single_cpu_collapse_fails_fast(tmp_path: Path) -> None:
    mpirun = shutil.which("mpirun")
    if mpirun is None:
        pytest.skip("mpirun is unavailable")
    selected_cpu = sorted(os.sched_getaffinity(0))[0]
    plan = {
        "required": True,
        "rank_count": 8,
        "selected_cpu_ids": [selected_cpu] * 8,
    }
    audit_dir = tmp_path / "collapsed_affinity"
    env = MODULE.lammps_stage_environment(
        os.environ.copy(),
        affinity_plan=plan,
        affinity_dir=audit_dir,
    )
    command = [
        mpirun,
        "--host", f"{AFFINITY.local_mpi_slot_host()[0]}:8",
        "--bind-to", "none",
        "--map-by", "slot",
        "-n", "8",
        sys.executable,
        str(Path(MODULE.__file__).with_name("lammps_rank_affinity.py")),
        "/bin/sleep", "10",
    ]
    started = time.monotonic()

    returncode, audit = MODULE.run_lammps_logged(
        command,
        tmp_path,
        tmp_path / "collapsed.stdout",
        env,
        plan,
        audit_dir,
        timeout_s=15.0,
    )

    assert returncode == AFFINITY.AFFINITY_FAILURE_RETURN_CODE
    assert audit["accepted"] is False
    assert audit["distinct_cpu_count"] == 1
    assert time.monotonic() - started < 5.0


def test_lbfgs_does_not_report_gpu_use_when_gpu_was_not_requested(
    tmp_path: Path, monkeypatch
) -> None:
    (tmp_path / "topol.top").write_text("[ system ]\ntest\n", encoding="ascii")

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
