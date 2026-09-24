import importlib.util
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "scripts/run_first_dry_qc.py"
SPEC = importlib.util.spec_from_file_location("run_first_dry_qc", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def test_finalizing_annealing_stdout_controls_command_audit(tmp_path: Path) -> None:
    (tmp_path / "annealing_cpu.stdout").write_text(
        "Command line:\n  gmx mdrun -ntmpi 1 -ntomp 32 -nb cpu -pme cpu -bonded cpu\n",
        encoding="utf-8",
    )
    gpu = tmp_path / "annealing_gpu.stdout"
    gpu.write_text(
        "Command line:\n"
        "  gmx mdrun -ntmpi 1 -ntomp 8 -nb gpu -pme gpu -bonded gpu "
        "-cpi annealing.cpt\n"
        "Using 1 MPI thread\nUsing 8 OpenMP threads\n"
        "Writing final coordinates.\n",
        encoding="utf-8",
    )

    record = MODULE._annealing_execution_record(tmp_path, "")

    assert record["command_source"] == str(gpu)
    assert record["allocation"] == {"ntmpi": 1, "ntomp": 8}
    assert record["acceleration"] == {
        "nonbonded": "gpu",
        "pme": "gpu",
        "bonded": "gpu",
    }
    assert record["checkpoint_resume"] is True
