from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys

from rdkit import Chem
from rdkit.Chem import Descriptors

from crosspargen.copolymer_input import write_copolymer_input_package


REPO_ROOT = Path(__file__).resolve().parents[1]
BENCHMARK_DIR = REPO_ROOT / "scripts" / "benchmarks"
FORCEFIELD_RUNNER = BENCHMARK_DIR / "run_a44_f3_pbd_ipdi_forcefield.sh"
DRY2D_RUNNER = BENCHMARK_DIR / "run_a44_f3_pbd_ipdi_dry2d.sh"
PIPELINE_RUNNER = (
    BENCHMARK_DIR / "run_a44_f3_pbd_ipdi_forcefield_and_dry2d.sh"
)
SUBMIT_RUNNER = BENCHMARK_DIR / "submit_a44_f3_pbd_ipdi_nohup.sh"

NORMAL_CU = "[*:1]C/C=C/C[*:2]"
REACTIVE_CU = "[*:1]C/C=C(CO)/C[*:2]"
BRANCH_CU = "[*:1]C/C=C(CO[*:3])/C[*:2]"
IPDI_SR_BRIDGE = (
    "[*:1]C(=O)NC[C@]1(C)C[C@H](NC(=O)[*:2])CC(C)(C)C1"
)


def test_a44_f3_surrogate_contract(tmp_path: Path) -> None:
    cru = [
        NORMAL_CU,
        REACTIVE_CU,
        NORMAL_CU,
        REACTIVE_CU,
        NORMAL_CU,
        REACTIVE_CU,
        NORMAL_CU,
    ]
    architecture_spec = {
        "cru_groups": [[value] for value in cru],
        "repeat_counts": [8, 1, 15, 1, 16, 1, 8],
    }
    package = tmp_path / "a44_f3"
    summary = write_copolymer_input_package(
        package,
        name="A44_DERIVED_F3_HO_PBD_IPDI_SR_CU50_SURROGATE",
        cru=cru,
        branching_residue=BRANCH_CU,
        branching_index=[1, 3, 5],
        crosslinker=IPDI_SR_BRIDGE,
        cu_charge=[0] * len(cru),
        starting_cap="H",
        ending_cap="H",
        crosslinker_charge=0,
        chains=10,
        cus_per_chain=50,
        crosslinks=15,
        box_height_nm=10.0,
        force_field_backend="ligpargen-full",
        resp_cap=None,
        auto_resp_cap=True,
        architecture_spec=architecture_spec,
    )

    assert summary["passed"] is True
    normalized = json.loads(
        (package / "normalized_chemical_input.json").read_text(encoding="utf-8")
    )
    assert normalized["branching_indices"] == [1, 3, 5]
    assert normalized["architecture"]["mode"] == "ordered_multiblock"
    sequence = normalized["architecture"]["expanded_sequence"]
    assert len(sequence) == 50
    assert [
        row["chain_cu_index"] for row in sequence if row["branch_eligible"]
    ] == [8, 24, 41]
    assert normalized["branching_residue"][
        "port_semantics_by_branching_index"
    ] == {
        "1": {"1": "previous CU", "2": "next CU", "3": "crosslinker"},
        "3": {"1": "previous CU", "2": "next CU", "3": "crosslinker"},
        "5": {"1": "previous CU", "2": "next CU", "3": "crosslinker"},
    }
    assert normalized["charge_constraints"][
        "crosslinked_product_target_charge"
    ] == 0

    target = json.loads((package / "target_system.json").read_text(encoding="utf-8"))
    assert target["chains"] == 10
    assert target["cus_per_chain"] == 50
    assert target["eligible_sites_per_chain"] == 3
    assert target["eligible_sites_total"] == 30
    assert target["crosslinks"] == 15
    assert target["expected_endpoints_per_chain"] == 3
    assert target["expected_counterions"] == 0

    ordinary_mass = Descriptors.MolWt(Chem.MolFromSmiles(NORMAL_CU))
    hydroxymethyl_mass = Descriptors.MolWt(Chem.MolFromSmiles(REACTIVE_CU))
    estimated_chain_molar_mass = 47 * ordinary_mass + 3 * hydroxymethyl_mass + 2.016
    assert abs(estimated_chain_molar_mass - 2800.69) < 10.0

    plan = json.loads(
        (package / "cu_state_resp_model_plan.json").read_text(encoding="utf-8")
    )
    assert plan["accepted"] is True
    assert plan["model_count"] == 5
    assert max(row["atom_count"] for row in plan["models"]) == 90
    assert all(row["resp_cap_atom_count"] > 0 for row in plan["models"])

    linker = Chem.MolFromSmiles(normalized["crosslinker"]["normalized"])
    assert linker is not None
    assert all(
        assignment != "?"
        for _atom, assignment in Chem.FindMolChiralCenters(
            linker, includeUnassigned=True, includeCIP=True
        )
    )


def test_a44_scripts_encode_the_audited_surrogate() -> None:
    forcefield = FORCEFIELD_RUNNER.read_text(encoding="utf-8")
    for expected in (
        "--name A44_DERIVED_F3_HO_PBD_IPDI_SR_CU50_SURROGATE",
        "--CRU0 '[*:1]C/C=C/C[*:2]'",
        "--CRU1 '[*:1]C/C=C(CO)/C[*:2]'",
        "--CRU-repeat 8 1 15 1 16 1 8",
        "--branching-residue '[*:1]C/C=C(CO[*:3])/C[*:2]'",
        "--branching-index0 none",
        "--branching-index1 0",
        "--branching-index2 none",
        "--branching-index3 0",
        "--branching-index4 none",
        "--branching-index5 0",
        "--branching-index6 none",
        "--crosslinker '[*:1]C(=O)NC[C@]1(C)C[C@H](NC(=O)[*:2])CC(C)(C)C1'",
        "--chains 10",
        "--crosslinks 15",
        "--force-field-backend ligpargen-full",
        "--ligpargen-charge-source resp",
        "--auto-resp",
        "--portable-package-out",
    ):
        assert expected in forcefield
    assert "--crosslinks 120" not in forcefield
    assert "--branching-index 1 3 5" not in forcefield

    dry2d = DRY2D_RUNNER.read_text(encoding="utf-8")
    for expected in (
        "package-validate",
        "dry2d-build",
        "--chains 10",
        "--cus-per-chain 50",
        "--crosslinks 15",
        "--box-height-nm 10.0",
        "--gromacs-ntomp 8",
        "--lammps-cpu-ranks 8",
        "--execute-topology",
        "--execute-cleanup",
        "--execute-formal-annealing",
        "--anneal-until-energy-saturated",
    ):
        assert expected in dry2d
    assert "not the source 50:50 difunctional/trifunctional HTPB mixture" in dry2d
    assert "finite_ordered_sequence_surrogate_not_single_periodic_cru" in dry2d


def test_a44_pipeline_runs_forcefield_before_dry2d(tmp_path: Path) -> None:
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
            "A44_WORK_ROOT": str(tmp_path / "work"),
            "A44_FORCEFIELD_RUNNER": str(forcefield),
            "A44_DRY2D_RUNNER": str(dry2d),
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
    status = (tmp_path / "work" / "a44_f3_forcefield_and_dry2d.status").read_text(
        encoding="utf-8"
    )
    assert "state=completed" in status


def test_a44_shell_scripts_parse() -> None:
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


def test_branching_index_help_distinguishes_legacy_and_multiblock() -> None:
    completed = subprocess.run(
        [sys.executable, "-m", "crosspargen.cli", "copolymer-input", "--help"],
        cwd=REPO_ROOT,
        check=False,
        capture_output=True,
        text=True,
    )

    assert completed.returncode == 0, completed.stderr
    help_text = " ".join(completed.stdout.split())
    assert "With legacy --CRU this is the CU position" in help_text
    assert "flattening all blocks in block order" in help_text
    assert "prefer one --branching-indexN declaration per --CRUN block" in help_text
