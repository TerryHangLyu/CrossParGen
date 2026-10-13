from __future__ import annotations

import json
from pathlib import Path

from crosspargen.copolymer_input import write_copolymer_input_package


REPO_ROOT = Path(__file__).resolve().parents[1]
A10_SCRIPT = REPO_ROOT / "scripts" / "benchmarks" / "run_a10_pva_hdi_forcefield.sh"


def test_a10_pure_pva_hdi_complete_bridge_contract(tmp_path: Path) -> None:
    package = tmp_path / "a10"
    summary = write_copolymer_input_package(
        package,
        name="A10_PURE_PVA_HDI_COMPLETE_BRIDGE",
        cru=["[*:1]CC(O)[*:2]"],
        branching_residue="[*:1]CC(O[*:3])[*:2]",
        branching_index=0,
        crosslinker="[*:1]C(=O)NCCCCCCNC(=O)[*:2]",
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
    assert normalized["charge_constraints"][
        "crosslinked_product_target_charge"
    ] == 0

    target = json.loads((package / "target_system.json").read_text(encoding="utf-8"))
    assert target["chains"] == 10
    assert target["cus_per_chain"] == 150
    assert target["crosslinks"] == 120
    assert target["expected_counterions"] == 0

    resp_plan = json.loads(
        (package / "cu_state_resp_model_plan.json").read_text(encoding="utf-8")
    )
    by_state = {row["state_type"]: row for row in resp_plan["models"]}
    assert by_state["starting"]["left_resp_cap"] == "H"
    assert by_state["ending"]["right_resp_cap"] == "H"
    assert by_state["ordinary"]["left_resp_cap"] == "CC(O)[*:1]"
    assert by_state["ordinary"]["right_resp_cap"] == "CC[*:1]"
    assert by_state["branch_crosslink_product"]["left_resp_cap"] == "CC(O)[*:1]"
    assert by_state["branch_crosslink_product"]["right_resp_cap"] == "CC[*:1]"
    assert all(row["resp_cap_atom_count"] > 0 for row in resp_plan["models"])


def test_a10_forcefield_script_uses_the_verified_simplified_contract() -> None:
    text = A10_SCRIPT.read_text(encoding="utf-8")
    for expected in (
        "--name A10_PURE_PVA_HDI_COMPLETE_BRIDGE",
        "--CRU '[*:1]CC(O)[*:2]'",
        "--branching-residue '[*:1]CC(O[*:3])[*:2]'",
        "--crosslinker '[*:1]C(=O)NCCCCCCNC(=O)[*:2]'",
        "--crosslinker-charge 0",
        "--chains 10",
        "--cus-per-chain 150",
        "--crosslinks 120",
        "--force-field-backend ligpargen-full",
        "--ligpargen-charge-source resp",
        "--auto-resp",
        "--portable-package-out",
    ):
        assert expected in text
