from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess

from crosspargen.copolymer_input import write_copolymer_input_package


REPO_ROOT = Path(__file__).resolve().parents[1]
BENCHMARK_DIR = REPO_ROOT / "scripts" / "benchmarks"
FORCEFIELD_RUNNER = BENCHMARK_DIR / "run_a31_pei_egde_forcefield.sh"
DRY2D_RUNNER = BENCHMARK_DIR / "run_a31_pei_egde_dry2d.sh"
PIPELINE_RUNNER = BENCHMARK_DIR / "run_a31_pei_egde_forcefield_and_dry2d.sh"
SUBMIT_RUNNER = BENCHMARK_DIR / "submit_a31_pei_egde_nohup.sh"


def test_a31_ssb_comb_pei_egde_contract(tmp_path: Path) -> None:
    package = tmp_path / "a31"
    summary = write_copolymer_input_package(
        package,
        name="A31_SSB_COMB_PEI_EGDE_PRIMARY_BRIDGE",
        cru=[
            "[*:1]NCC[*:2]",
            "[*:1]NCC[*:2]",
            "[*:1]N(CCN)CC[*:2]",
        ],
        branching_residue="[*:1]N(CCN[*:3])CC[*:2]",
        branching_index=2,
        crosslinker="[*:1]CC(O)COCCOCC(O)C[*:2]",
        cu_charge=[0, 0, 0],
        starting_cap="H",
        ending_cap="H",
        crosslinker_charge=0,
        chains=10,
        cus_per_chain=114,
        crosslinks=120,
        box_height_nm=10.0,
        force_field_backend="ligpargen-full",
        resp_cap=None,
        auto_resp_cap=True,
    )

    assert summary["passed"] is True
    normalized = json.loads(
        (package / "normalized_chemical_input.json").read_text(encoding="utf-8")
    )
    assert normalized["branching_index"] == 2
    assert normalized["branching_residue"]["port_semantics"] == {
        "1": "previous CU",
        "2": "next CU",
        "3": "crosslinker",
    }
    assert normalized["charge_constraints"][
        "crosslinked_product_target_charge"
    ] == 0

    target = json.loads((package / "target_system.json").read_text(encoding="utf-8"))
    assert target["chains"] == 10
    assert target["cus_per_chain"] == 114
    assert target["crosslinks"] == 120
    assert target["eligible_sites_total"] == 380
    assert target["expected_counterions"] == 0

    resp_plan = json.loads(
        (package / "cu_state_resp_model_plan.json").read_text(encoding="utf-8")
    )
    assert resp_plan["accepted"] is True
    assert {row["state_type"] for row in resp_plan["models"]} == {
        "starting",
        "ordinary",
        "ending",
        "branch_crosslink_product",
    }
    assert all(row["resp_cap_atom_count"] > 0 for row in resp_plan["models"])
    assert all(row["target_retained_charge"] == 0 for row in resp_plan["models"])


def test_a31_scripts_encode_complete_ssb_repeats_and_full_dry2d() -> None:
    forcefield = FORCEFIELD_RUNNER.read_text(encoding="utf-8")
    for expected in (
        "--name A31_SSB_COMB_PEI_EGDE_PRIMARY_BRIDGE",
        "--CRU '[*:1]NCC[*:2]' '[*:1]NCC[*:2]' '[*:1]N(CCN)CC[*:2]'",
        "--branching-residue '[*:1]N(CCN[*:3])CC[*:2]'",
        "--branching-index 2",
        "--crosslinker '[*:1]CC(O)COCCOCC(O)C[*:2]'",
        "--CU-charge 0 0 0",
        "--cus-per-chain 114",
        "--crosslinks 120",
        "--auto-resp-cap",
        "--auto-resp",
        "--portable-package-out",
    ):
        assert expected in forcefield

    dry2d = DRY2D_RUNNER.read_text(encoding="utf-8")
    for expected in (
        "package-validate",
        "dry2d-build",
        "--chains 10",
        "--cus-per-chain 114",
        "--crosslinks 120",
        "--box-height-nm 10.0",
        "--gromacs-ntomp 8",
        "--lammps-cpu-ranks 8",
        "--execute-topology",
        "--execute-cleanup",
        "--execute-formal-annealing",
        "--anneal-until-energy-saturated",
    ):
        assert expected in dry2d
    assert "effective_ethyleneimine_units_per_chain=152" in dry2d


def test_a31_pipeline_runs_forcefield_before_dry2d(tmp_path: Path) -> None:
    trace = tmp_path / "trace.txt"
    forcefield = tmp_path / "forcefield.sh"
    dry2d = tmp_path / "dry2d.sh"
    forcefield.write_text(
        '#!/usr/bin/env bash\nprintf "forcefield\\n" >> "$TRACE_PATH"\n',
        encoding="utf-8",
    )
    dry2d.write_text(
        '#!/usr/bin/env bash\nprintf "dry2d\\n" >> "$TRACE_PATH"\n',
        encoding="utf-8",
    )
    env = os.environ.copy()
    env.update(
        {
            "A31_WORK_ROOT": str(tmp_path / "work"),
            "A31_FORCEFIELD_RUNNER": str(forcefield),
            "A31_DRY2D_RUNNER": str(dry2d),
            "TRACE_PATH": str(trace),
        }
    )

    completed = subprocess.run(
        ["bash", str(PIPELINE_RUNNER)],
        check=False,
        capture_output=True,
        text=True,
        env=env,
    )

    assert completed.returncode == 0, completed.stderr
    assert trace.read_text(encoding="utf-8").splitlines() == [
        "forcefield",
        "dry2d",
    ]
    status = (tmp_path / "work" / "a31_forcefield_and_dry2d.status").read_text(
        encoding="utf-8"
    )
    assert "state=completed" in status


def test_a31_shell_scripts_parse() -> None:
    for script in (
        FORCEFIELD_RUNNER,
        DRY2D_RUNNER,
        PIPELINE_RUNNER,
        SUBMIT_RUNNER,
    ):
        completed = subprocess.run(
            ["bash", "-n", str(script)],
            check=False,
            capture_output=True,
            text=True,
        )
        assert completed.returncode == 0, f"{script}: {completed.stderr}"
