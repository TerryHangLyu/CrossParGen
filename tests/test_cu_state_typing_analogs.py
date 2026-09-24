from __future__ import annotations

from crosspargen.cu_state_typing import (
    _write_chemical_analog_assignment_audit,
)


def test_positive_imidazolium_ring_assignment_is_audited_as_analog(
    tmp_path,
) -> None:
    rows = [
        {
            "target_state": "CU1_BRANCH",
            "rtp_atom_name": "N12",
            "element": "N",
            "formal_charge": "1",
            "positive_aromatic_ring_context": "True",
            "atom_type": "opls_559",
            "source_model": "branch",
            "source_atom": "N_BRANCH",
        },
        {
            "target_state": "CU1_NORMAL",
            "rtp_atom_name": "N12",
            "element": "N",
            "formal_charge": "0",
            "positive_aromatic_ring_context": "False",
            "atom_type": "opls_559",
            "source_model": "ordinary",
            "source_atom": "N_NORMAL",
        },
    ]

    audit = _write_chemical_analog_assignment_audit(tmp_path, rows)

    assert audit["assignment_count"] == 1
    assert audit["production_ready"] is False
    assert audit["assignments"][0]["target_state"] == "CU1_BRANCH"


def test_native_neutral_imidazole_assignment_has_no_analog_caveat(
    tmp_path,
) -> None:
    audit = _write_chemical_analog_assignment_audit(
        tmp_path,
        [
            {
                "target_state": "CU1_NORMAL",
                "rtp_atom_name": "N12",
                "positive_aromatic_ring_context": "False",
                "atom_type": "opls_559",
            }
        ],
    )

    assert audit["assignment_count"] == 0
    assert audit["production_ready"] is True
