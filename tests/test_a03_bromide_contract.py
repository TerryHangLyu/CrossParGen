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
