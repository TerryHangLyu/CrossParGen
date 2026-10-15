from __future__ import annotations

import json
from pathlib import Path

from rdkit import Chem

from crosspargen.copolymer_input import write_copolymer_input_package


REPO_ROOT = Path(__file__).resolve().parents[1]
A32_SCRIPT = (
    REPO_ROOT
    / "scripts"
    / "benchmarks"
    / "run_a32_pbi_pdbx_m_state_forcefield.sh"
)

CRU = "[*:1]c1nc2ccc(-c3ccc4[nH]c(-c5cccc([*:2])c5)nc4c3)cc2[nH]1"
BRANCH = "[*:1]c1n([*:3])c2ccc(-c3ccc4[nH]c(-c5cccc([*:2])c5)nc4c3)cc2n1"
LINKER = "[*:1]Cc1ccc(C[*:2])cc1"


def test_a32_neutral_m_state_complete_bridge_contract(tmp_path: Path) -> None:
    package = tmp_path / "a32"
    summary = write_copolymer_input_package(
        package,
        name="A32_M_PBI_PDBX_NEUTRAL_BRIDGE",
        cru=[CRU],
        branching_residue=BRANCH,
        branching_index=0,
        crosslinker=LINKER,
        cu_charge=[0],
        starting_cap="H",
        ending_cap="H",
        crosslinker_charge=0,
        chains=10,
        cus_per_chain=150,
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
    assert normalized["branching_residue"]["port_semantics"] == {
        "1": "previous CU",
        "2": "next CU",
        "3": "crosslinker",
    }
    assert normalized["branching_residue"]["inference_basis"][
        "branching_port_neighbors"
    ]["3"].startswith("N")
    assert normalized["charge_constraints"][
        "crosslinked_product_target_charge"
    ] == 0
    assert normalized["charge_constraints"]["counterion_species"] == "none"

    ordinary = Chem.MolFromSmiles(CRU)
    branch = Chem.MolFromSmiles(BRANCH)
    assert ordinary is not None and branch is not None
    assert sum(atom.GetSymbol() == "N" for atom in ordinary.GetAtoms()) == 4
    assert sum(atom.GetSymbol() == "N" for atom in branch.GetAtoms()) == 4
    assert sum(
        atom.GetTotalNumHs() for atom in ordinary.GetAtoms() if atom.GetSymbol() == "N"
    ) == 2
    assert sum(
        atom.GetTotalNumHs() for atom in branch.GetAtoms() if atom.GetSymbol() == "N"
    ) == 1
    branch_port = next(atom for atom in branch.GetAtoms() if atom.GetAtomMapNum() == 3)
    branch_n = branch_port.GetNeighbors()[0]
    assert branch_n.GetSymbol() == "N"
    assert branch_n.GetDegree() == 3

    target = json.loads((package / "target_system.json").read_text(encoding="utf-8"))
    assert target["eligible_sites_total"] == 1500
    assert target["crosslinks"] == 120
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
    by_state = {row["state_type"]: row for row in resp_plan["models"]}
    assert by_state["starting"]["left_resp_cap"] == "H"
    assert by_state["starting"]["right_resp_cap"] == "c1ccc2[nH]c([*:1])nc2c1"
    assert by_state["ordinary"]["left_resp_cap"] == "c1ccc([*:1])cc1"
    assert by_state["ordinary"]["right_resp_cap"] == "c1ccc2[nH]c([*:1])nc2c1"
    assert by_state["ending"]["left_resp_cap"] == "c1ccc([*:1])cc1"
    assert by_state["ending"]["right_resp_cap"] == "H"
    assert (
        by_state["branch_crosslink_product"]["left_resp_cap"]
        == "c1ccc([*:1])cc1"
    )
    assert (
        by_state["branch_crosslink_product"]["right_resp_cap"]
        == "c1ccc2[nH]c([*:1])nc2c1"
    )
    assert all(row["target_retained_charge"] == 0 for row in resp_plan["models"])
    assert all(row["resp_cap_atom_count"] > 0 for row in resp_plan["models"])


def test_a32_forcefield_script_uses_verified_m_state_contract() -> None:
    text = A32_SCRIPT.read_text(encoding="utf-8")
    for expected in (
        "--name A32_M_PBI_PDBX_NEUTRAL_BRIDGE",
        f"--CRU '{CRU}'",
        f"--branching-residue '{BRANCH}'",
        f"--crosslinker '{LINKER}'",
        "--crosslinker-charge 0",
        "--starting-cap H",
        "--ending-cap H",
        "--auto-resp-cap",
        "--chains 10",
        "--cus-per-chain 150",
        "--crosslinks 120",
        "--force-field-backend boss-direct",
        "--ligpargen-charge-source resp",
        "--boss-max-atoms 900",
        "--auto-resp",
        "--portable-package-out",
    ):
        assert expected in text
    assert "--ligpargen-command" not in text
    assert "A32_M_PBI_PDBX_BOSS_DIRECT_RESP.cpgpkg" in text


def test_a32_dry2d_uses_direct_boss_resp_package() -> None:
    dry2d_script = (
        REPO_ROOT
        / "scripts"
        / "benchmarks"
        / "run_a32_pbi_pdbx_m_state_dry2d.sh"
    ).read_text(encoding="utf-8")
    assert "A32_M_PBI_PDBX_BOSS_DIRECT_RESP.cpgpkg" in dry2d_script
    assert "A32_M_PBI_PDBX_LIGPARGEN_RESP.cpgpkg" not in dry2d_script
