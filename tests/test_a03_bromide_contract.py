from __future__ import annotations

import json
from pathlib import Path

from crosspargen.copolymer_input import write_copolymer_input_package


def test_a03_complete_bridge_contract_records_bromide_counterions(
    tmp_path: Path,
) -> None:
    package = tmp_path / "a03"
    summary = write_copolymer_input_package(
        package,
        name="A03_P4VP_DBB_COMPLETE_BRIDGE",
        cru=["[*:1]C(c1ccncc1)C[*:2]"],
        branching_residue="[*:1]C(c1cc[n+]([*:3])cc1)C[*:2]",
        branching_index=0,
        crosslinker="[*:1]CCCC[*:2]",
        cu_charge=[0],
        crosslinker_charge=2,
        counterion_species="BR",
        chains=10,
        cus_per_chain=150,
        crosslinks=120,
        box_height_nm=10.0,
        force_field_backend="ligpargen-full",
        resp_cap=None,
        auto_resp_cap=True,
    )

    normalized = json.loads(
        (package / "normalized_chemical_input.json").read_text(encoding="utf-8")
    )
    target = json.loads(
        (package / "target_system.json").read_text(encoding="utf-8")
    )
    assert summary["passed"] is True
    assert normalized["branching_residue"]["port_semantics"] == {
        "1": "previous CU",
        "2": "next CU",
        "3": "crosslinker",
    }
    assert normalized["charge_constraints"] == {
        "CU_charge": [0],
        "crosslinker_charge_semantics": (
            "target net charge of retained branch_A + crosslinker + branch_B "
            "product, excluding RESP caps"
        ),
        "crosslinked_product_target_charge": 2,
        "counterion_species": "BR",
        "counterion_charge_e": -1,
    }
    assert target["counterion_species"] == "BR"
    assert target["expected_counterions"] == 240
    assert "--counterion" in target["original_cli_tokens"]
    assert "BR" in target["original_cli_tokens"]

    resp_plan = json.loads(
        (package / "cu_state_resp_model_plan.json").read_text(encoding="utf-8")
    )
    assert not (package / "resp_model_plan.json").exists()
    assert resp_plan["granularity"] == "CU_state"
    by_state = {row["state_type"]: row for row in resp_plan["models"]}
    assert by_state["starting"]["left_resp_cap"] == "H"
    assert by_state["starting"]["right_resp_cap"] == "CC(C)[*:1]"
    assert by_state["ordinary"]["left_resp_cap"] == "CC[*:1]"
    assert by_state["ordinary"]["right_resp_cap"] == "CC(C)[*:1]"
    assert by_state["ending"]["left_resp_cap"] == "CC[*:1]"
    assert by_state["ending"]["right_resp_cap"] == "H"
    assert by_state["branch_crosslink_product"]["left_resp_cap"] == "CC[*:1]"
    assert by_state["branch_crosslink_product"]["right_resp_cap"] == "CC(C)[*:1]"
    assert all(row["resp_cap_atom_count"] > 0 for row in resp_plan["models"])

    constraints = json.loads(
        (package / "resp_charge_constraints.json").read_text(encoding="utf-8")
    )
    assert all(
        row["excluded_resp_cap_atom_ids"]
        for row in constraints["constraints"]
    )
