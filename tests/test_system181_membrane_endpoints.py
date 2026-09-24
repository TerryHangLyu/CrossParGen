import json
from pathlib import Path

import pytest

from crosspargen.system181_membrane import _crosslinker_endpoint_contract


def _write_specbond_audit(package: Path, rules: list[dict]) -> None:
    target = package / "cu_state_forcefield"
    target.mkdir(parents=True)
    (target / "cu_state_specbond_generation_audit.json").write_text(
        json.dumps({"accepted_as_plan": True, "rules": rules}),
        encoding="utf-8",
    )


def test_crosslinker_endpoints_come_from_generated_specbond_plan(tmp_path: Path) -> None:
    _write_specbond_audit(
        tmp_path,
        [
            {
                "branch_project_role": "branch_A",
                "linker_atom": "CX1",
                "target_distance_nm": 0.153,
            },
            {
                "branch_project_role": "branch_B",
                "linker_atom": "CX17",
                "target_distance_nm": 0.153,
            },
        ],
    )

    contract = _crosslinker_endpoint_contract(tmp_path)
    assert contract["A"]["linker_atom"] == "CX1"
    assert contract["B"]["linker_atom"] == "CX17"
    assert contract["B"]["target_distance_A"] == pytest.approx(1.53)


def test_crosslinker_endpoint_contract_rejects_ambiguous_role(tmp_path: Path) -> None:
    _write_specbond_audit(
        tmp_path,
        [
            {
                "branch_project_role": "branch_A",
                "linker_atom": "A1",
                "target_distance_nm": 0.15,
            },
            {
                "branch_project_role": "branch_A",
                "linker_atom": "A2",
                "target_distance_nm": 0.15,
            },
            {
                "branch_project_role": "branch_B",
                "linker_atom": "B1",
                "target_distance_nm": 0.15,
            },
        ],
    )

    with pytest.raises(ValueError, match="Ambiguous crosslinker endpoint"):
        _crosslinker_endpoint_contract(tmp_path)
