from __future__ import annotations

import json
from pathlib import Path

import pytest

from crosspargen.copolymer_input import write_copolymer_input_package


def _write_negative_product_package(
    path: Path,
    *,
    counterion_species: str = "AUTO",
) -> dict[str, object]:
    return write_copolymer_input_package(
        path,
        name="NEGATIVE_PRODUCT_PROBE",
        cru=["[*:1]CC(C(=O)O)[*:2]"],
        branching_residue="[*:1]CC(C(=O)O[*:3])[*:2]",
        branching_index=0,
        crosslinker="[*:1]CC[*:2]",
        cu_charge=[0],
        crosslinker_charge=-2,
        counterion_species=counterion_species,
        chains=2,
        cus_per_chain=10,
        crosslinks=1,
        box_height_nm=10.0,
        force_field_backend="ligpargen-full",
        resp_cap=None,
        auto_resp_cap=True,
    )


def test_copolymer_input_auto_selects_sodium_for_negative_product(
    tmp_path: Path,
) -> None:
    package = tmp_path / "negative"
    summary = _write_negative_product_package(package)

    normalized = json.loads(
        (package / "normalized_chemical_input.json").read_text(encoding="utf-8")
    )
    target = json.loads(
        (package / "target_system.json").read_text(encoding="utf-8")
    )
    input_audit = json.loads(
        (package / "chemical_input_audit.json").read_text(encoding="utf-8")
    )

    assert summary["passed"] is True
    assert normalized["charge_constraints"]["counterion_species"] == "NA"
    assert normalized["charge_constraints"]["counterion_charge_e"] == 1.0
    assert target["crosslinked_product_charge"] == -2
    assert target["counterion_species"] == "NA"
    assert target["counterion_charge_e"] == 1.0
    assert target["expected_counterions"] == 2
    assert input_audit["input"]["counterion_species_requested"] == "AUTO"
    assert "--counterion" in target["original_cli_tokens"]
    assert "NA" in target["original_cli_tokens"]


def test_copolymer_input_rejects_anion_for_negative_product(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="requires a monovalent cation"):
        _write_negative_product_package(tmp_path / "wrong_sign", counterion_species="CL")
