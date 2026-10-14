from __future__ import annotations

import json
from pathlib import Path
import subprocess

import pytest

from crosspargen.copolymer_input import write_copolymer_input_package


REPO_ROOT = Path(__file__).resolve().parents[1]
BENCHMARK_DIR = REPO_ROOT / "scripts" / "benchmarks"
GENERIC_RUNNER = BENCHMARK_DIR / "run_t2_primary_source_forcefield_and_dry2d.sh"
GENERIC_SUBMITTER = BENCHMARK_DIR / "submit_t2_primary_source_nohup.sh"
WRAPPERS = (
    BENCHMARK_DIR / "run_a01_ps_pdcmb_forcefield_and_dry2d.sh",
    BENCHMARK_DIR / "run_a13_paa_bdde_forcefield_and_dry2d.sh",
    BENCHMARK_DIR / "run_a19_cellulose_bdde_forcefield_and_dry2d.sh",
    BENCHMARK_DIR / "run_b16_sbr_s3_forcefield_and_dry2d.sh",
    BENCHMARK_DIR / "submit_a01_ps_pdcmb_nohup.sh",
    BENCHMARK_DIR / "submit_a13_paa_bdde_nohup.sh",
    BENCHMARK_DIR / "submit_a19_cellulose_bdde_nohup.sh",
    BENCHMARK_DIR / "submit_b16_sbr_s3_nohup.sh",
)


def _normalized(package: Path) -> dict:
    return json.loads(
        (package / "normalized_chemical_input.json").read_text(encoding="utf-8")
    )


def _target(package: Path) -> dict:
    return json.loads((package / "target_system.json").read_text(encoding="utf-8"))


def test_a01_para_ps_pdcmb_contract(tmp_path: Path) -> None:
    package = tmp_path / "a01"
    summary = write_copolymer_input_package(
        package,
        name="A01_PS_PDCMB_PARA_COMPLETE_BRIDGE",
        cru=["[*:1]C(c1ccccc1)C[*:2]"],
        branching_residue="[*:1]C(c1ccc([*:3])cc1)C[*:2]",
        branching_index=0,
        crosslinker="[*:1]Cc1ccc(C[*:2])cc1",
        cu_charge=[0],
        starting_cap="H",
        ending_cap="H",
        resp_cap=None,
        auto_resp_cap=True,
        crosslinker_charge=0,
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        box_height_nm=10.0,
        force_field_backend="ligpargen-full",
    )

    assert summary["passed"] is True
    normalized = _normalized(package)
    assert normalized["branching_residue"]["port_semantics"]["3"] == "crosslinker"
    assert normalized["crosslinker"]["normalized"] == "[*:1]Cc1ccc(C[*:2])cc1"
    assert _target(package)["expected_counterions"] == 0


def test_a13_neutral_paa_bdde_contract(tmp_path: Path) -> None:
    package = tmp_path / "a13"
    summary = write_copolymer_input_package(
        package,
        name="A13_NEUTRAL_PAA_BDDE_COMPLETE_BRIDGE",
        cru=["[*:1]CC(C(=O)O)[*:2]"],
        branching_residue="[*:1]CC(C(=O)O[*:3])[*:2]",
        branching_index=0,
        crosslinker="[*:1]CC(O)COCCCCOCC(O)C[*:2]",
        cu_charge=[0],
        starting_cap="H",
        ending_cap="H",
        resp_cap=None,
        auto_resp_cap=True,
        crosslinker_charge=0,
        chains=10,
        cus_per_chain=150,
        crosslinks=15,
        box_height_nm=10.0,
        force_field_backend="ligpargen-full",
    )

    assert summary["passed"] is True
    normalized = _normalized(package)
    assert normalized["ordered_CU"][0]["net_charge"] == 0
    assert normalized["branching_residue"]["port_semantics"]["3"] == "crosslinker"
    target = _target(package)
    assert target["crosslinks"] == 15
    assert 2 * target["crosslinks"] // target["chains"] == 3


def test_a19_cellulose_c6_bdde_contract_and_caps(tmp_path: Path) -> None:
    package = tmp_path / "a19"
    ordinary = "OC[C@H]1O[C@@H](O[*:1])[C@H](O)[C@@H](O)[C@@H]1[*:2]"
    branch = "[*:3]OC[C@H]1O[C@@H](O[*:1])[C@H](O)[C@@H](O)[C@@H]1[*:2]"
    summary = write_copolymer_input_package(
        package,
        name="A19_CELLULOSE_C6_BDDE_COMPLETE_BRIDGE_SURROGATE",
        cru=[ordinary],
        branching_residue=branch,
        branching_index=0,
        crosslinker="[*:1]CC(O)COCCCCOCC(O)C[*:2]",
        cu_charge=[0],
        starting_cap="H",
        ending_cap="O[*]",
        resp_cap=None,
        auto_resp_cap=True,
        crosslinker_charge=0,
        chains=10,
        cus_per_chain=180,
        crosslinks=120,
        box_height_nm=10.0,
        force_field_backend="ligpargen-full",
    )

    assert summary["passed"] is True
    normalized = _normalized(package)
    assert normalized["physical_caps"]["ending"]["normalized"] == "O[*:1]"
    assert normalized["branching_residue"]["port_semantics"] == {
        "1": "previous CU",
        "2": "next CU",
        "3": "crosslinker",
    }
    cap_audit = json.loads(
        (package / "physical_cap_connection_audit.json").read_text(encoding="utf-8")
    )
    assert cap_audit["accepted"] is True
    assert cap_audit["production_chemistry_confirmation_required"] is False
    assert _target(package)["cus_per_chain"] == 180


def test_b16_periodic_sbr_s3_contract(tmp_path: Path) -> None:
    package = tmp_path / "b16"
    motif = [
        "[*:1]C(c1ccccc1)C[*:2]",
        "[*:1]C/C=C/C[*:2]",
        "[*:1]CC(C=C)[*:2]",
        "[*:1]C/C=C/C[*:2]",
        r"[*:1]C/C=C\C[*:2]",
        "[*:1]C/C=C/C[*:2]",
        "[*:1]CC(C=C)[*:2]",
        "[*:1]C/C=C/C[*:2]",
        "[*:1]C/C=C/C[*:2]",
        "[*:1]C/C=C/C[*:2]",
    ]
    summary = write_copolymer_input_package(
        package,
        name="B16_SBR_S3_PERIODIC_MOTIF_SURROGATE",
        cru=motif,
        branching_residue="[*:1]C/C=C([*:3])/C[*:2]",
        branching_index=[1, 3, 5, 7, 8, 9],
        crosslinker="[*:1]SSS[*:2]",
        cu_charge=[0] * 10,
        starting_cap="H",
        ending_cap="H",
        resp_cap=None,
        auto_resp_cap=True,
        crosslinker_charge=0,
        chains=10,
        cus_per_chain=100,
        crosslinks=15,
        box_height_nm=10.0,
        force_field_backend="ligpargen-full",
    )

    assert summary["passed"] is True
    normalized = _normalized(package)
    assert normalized["branching_indices"] == [1, 3, 5, 7, 8, 9]
    assert normalized["crosslinker"]["normalized"] == "[*:1]SSS[*:2]"
    sequence = normalized["architecture"]["expanded_sequence"]
    assert len(sequence) == 100
    assert sum(row["branch_eligible"] for row in sequence) == 60
    target = _target(package)
    assert target["eligible_sites_total"] == 600
    assert target["crosslinks"] == 15


@pytest.mark.parametrize("script", (GENERIC_RUNNER, GENERIC_SUBMITTER, *WRAPPERS))
def test_t2_shell_scripts_parse(script: Path) -> None:
    completed = subprocess.run(
        ["bash", "-n", str(script)],
        check=False,
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, f"{script}: {completed.stderr}"


def test_t2_runner_encodes_full_workflow_and_model_boundaries() -> None:
    runner = GENERIC_RUNNER.read_text(encoding="utf-8")
    for expected in (
        "10.1002/pol.1973.170110706",
        "10.1016/j.reactfunctpolym.2019.05.012",
        "10.3390/gels10080523",
        "10.1016/j.polymer.2021.123704",
        "para-site PS/DCMB chemistry benchmark",
        "0%-neutralized PAA/BDDE",
        "C6-only BDDE surrogate",
        "trans-1,4-only S3 attachment",
        "--portable-package-out",
        "package-validate",
        "dry2d-build",
        "--execute-topology",
        "--execute-cleanup",
        "--execute-formal-annealing",
        "--anneal-until-energy-saturated",
    ):
        assert expected in runner

    assert "10.1021/ma035760j" not in runner
    assert "A47" not in runner
