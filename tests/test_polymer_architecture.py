from __future__ import annotations

import csv
import json
from argparse import Namespace
from pathlib import Path

import pytest

from crosspargen.cli import (
    _prepare_copolymer_architecture_args,
    _rewrite_indexed_copolymer_options,
)
from crosspargen.polymer_architecture import (
    CRUBlockSpec,
    build_explicit_architecture,
)
from crosspargen.copolymer_input import (
    confirm_automatic_resp_caps_after_ligpargen,
    write_copolymer_input_package,
)


def _args(**overrides: object) -> Namespace:
    values: dict[str, object] = {
        "cru": None,
        "cru_blocks": [
            ["0", "[*]CC[*]", "[*]CO[*]"],
            ["1", "[*]C(=O)OCCCCCCO[*]"],
        ],
        "cru_repeat": [9, 12],
        "cu_charge": None,
        "cu_charge_blocks": [["0", "0", "0"], ["1", "0"]],
        "resp_cap": None,
        "resp_cap_blocks": [["0", "[C[*]]", "[C[*]]"], ["1", "[C[*]]"]],
        "branching_index": None,
        "branching_index_blocks": None,
        "cus_per_chain": None,
    }
    values.update(overrides)
    return Namespace(**values)


def test_indexed_cli_aliases_are_open_ended() -> None:
    assert _rewrite_indexed_copolymer_options(
        ["copolymer-input", "--CRU12", "[*]CC[*]", "--CU-charge12", "0"]
    ) == [
        "copolymer-input",
        "--CRU-block",
        "12",
        "[*]CC[*]",
        "--CU-charge-block",
        "12",
        "0",
    ]

    assert _rewrite_indexed_copolymer_options(
        [
            "copolymer-input",
            "--branching-index0",
            "none",
            "--branching-index12",
            "0",
        ]
    ) == [
        "copolymer-input",
        "--branching-index-block",
        "0",
        "none",
        "--branching-index-block",
        "12",
        "0",
    ]


def test_indexed_branching_indices_are_local_to_each_cru_block() -> None:
    args = _args(
        branching_index_blocks=[["0", "1"], ["1", "0"]],
    )

    spec = _prepare_copolymer_architecture_args(args)

    assert spec is not None
    assert args.branching_index == [1, 2]
    assert spec["branching_index_groups"] == [[1], [0]]
    assert spec["branching_index_input_mode"] == "indexed_cru_local"


def test_indexed_branching_none_is_explicit_and_required_for_each_block() -> None:
    args = _args(
        branching_index_blocks=[["0", "none"], ["1", "0"]],
    )
    spec = _prepare_copolymer_architecture_args(args)
    assert spec is not None
    assert args.branching_index == [2]
    assert spec["branching_index_groups"] == [[], [0]]

    with pytest.raises(ValueError, match="one indexed --branching-indexN"):
        _prepare_copolymer_architecture_args(
            _args(branching_index_blocks=[["0", "none"]])
        )


def test_indexed_branching_rejects_flat_mix_and_out_of_range_local_index() -> None:
    with pytest.raises(ValueError, match="Do not combine flat"):
        _prepare_copolymer_architecture_args(
            _args(
                branching_index=[1],
                branching_index_blocks=[["0", "none"], ["1", "0"]],
            )
        )

    with pytest.raises(ValueError, match="outside this CRU block"):
        _prepare_copolymer_architecture_args(
            _args(
                branching_index_blocks=[["0", "2"], ["1", "none"]],
            )
        )


def test_multiblock_cli_is_flattened_with_derived_chain_length() -> None:
    args = _args()
    spec = _prepare_copolymer_architecture_args(args)
    assert spec is not None
    assert args.cru == ["[*]CC[*]", "[*]CO[*]", "[*]C(=O)OCCCCCCO[*]"]
    assert args.cu_charge == [0, 0, 0]
    assert args.resp_cap == ["[C[*]]", "[C[*]]", "[C[*]]"]
    assert args.cus_per_chain == 30
    assert spec["repeat_counts"] == [9, 12]


def test_ligpargen_resp_implicitly_enables_automatic_resp_caps() -> None:
    args = _args(
        cru=["[*]C(c1ccccc1)C[*]"],
        cru_blocks=None,
        cru_repeat=None,
        cu_charge=[0],
        cu_charge_blocks=None,
        resp_cap=None,
        resp_cap_blocks=None,
        force_field_backend="ligpargen-full",
        ligpargen_charge_source="resp",
        auto_resp_cap=False,
    )

    assert _prepare_copolymer_architecture_args(args) is None
    assert args.auto_resp_cap is True
    assert args.resp_cap is None


def test_explicit_resp_cap_overrides_ligpargen_resp_automatic_mode() -> None:
    args = _args(
        cru=["[*]C(c1ccccc1)C[*]"],
        cru_blocks=None,
        cru_repeat=None,
        cu_charge=[0],
        cu_charge_blocks=None,
        resp_cap=["[C[*]]"],
        resp_cap_blocks=None,
        force_field_backend="ligpargen-full",
        ligpargen_charge_source="resp",
        auto_resp_cap=False,
    )

    assert _prepare_copolymer_architecture_args(args) is None
    assert args.auto_resp_cap is False
    assert args.resp_cap == ["[C[*]]"]


def test_multiblock_cli_rejects_conflicting_cu_count() -> None:
    with pytest.raises(ValueError, match="expands to 30"):
        _prepare_copolymer_architecture_args(_args(cus_per_chain=31))


def test_explicit_architecture_records_terminals_and_junction() -> None:
    rows = [
        {"branch_eligible": False},
        {"branch_eligible": True},
        {"branch_eligible": False},
    ]
    architecture = build_explicit_architecture(
        [CRUBlockSpec(0, (0, 1), 9), CRUBlockSpec(1, (2,), 12)],
        cu_rows=rows,
    )
    sequence = architecture["expanded_sequence"]
    assert len(sequence) == 30
    assert [row["cu_library_index"] for row in sequence[:4]] == [0, 1, 0, 1]
    assert [row["cu_library_index"] for row in sequence[-12:]] == [2] * 12
    assert sequence[0]["terminal_state"] == "START"
    assert sequence[-1]["terminal_state"] == "END"
    assert all(row["terminal_state"] == "NORMAL" for row in sequence[1:-1])
    assert architecture["block_junctions"] == [
        {
            "junction_index": 0,
            "left_block_index": 0,
            "right_block_index": 1,
            "left_chain_cu_index": 17,
            "right_chain_cu_index": 18,
            "left_cu_library_index": 1,
            "right_cu_library_index": 2,
        }
    ]


def test_explicit_three_block_architecture_preserves_order_and_junctions() -> None:
    architecture = build_explicit_architecture(
        [
            CRUBlockSpec(0, (0, 1), 2),
            CRUBlockSpec(1, (2,), 3),
            CRUBlockSpec(2, (3, 4), 1),
        ],
        cu_rows=[{"branch_eligible": False} for _ in range(5)],
    )
    sequence = architecture["expanded_sequence"]
    assert [row["cu_library_index"] for row in sequence] == [
        0,
        1,
        0,
        1,
        2,
        2,
        2,
        3,
        4,
    ]
    assert [
        (row["left_chain_cu_index"], row["right_chain_cu_index"])
        for row in architecture["block_junctions"]
    ] == [(3, 4), (6, 7)]
    assert sequence[0]["terminal_state"] == "START"
    assert sequence[-1]["terminal_state"] == "END"
    assert all(row["terminal_state"] == "NORMAL" for row in sequence[1:-1])


def test_multiblock_package_writes_expanded_sequence_csv(tmp_path: Path) -> None:
    architecture_spec = {
        "cru_groups": [["[*]CC[*]", "[*]CO[*]"], ["[*]C(=O)OCCO[*]"]],
        "repeat_counts": [2, 3],
    }
    write_copolymer_input_package(
        tmp_path,
        name="BLOCK_TEST",
        cru=["[*]CC[*]", "[*]CO[*]", "[*]C(=O)OCCO[*]"],
        cu_charge=[0, 0, 0],
        resp_cap=["[C[*]]", "[C[*]]", "[C[*]]"],
        starting_cap="[*]CO",
        ending_cap="H",
        cus_per_chain=7,
        architecture_spec=architecture_spec,
    )

    with (tmp_path / "expanded_chain_sequence.csv").open(
        newline="", encoding="utf-8"
    ) as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 7
    assert [int(row["cu_library_index"]) for row in rows] == [0, 1, 0, 1, 2, 2, 2]
    assert rows[0]["terminal_state"] == "START"
    assert rows[-1]["terminal_state"] == "END"
    assert rows[0]["component_smiles"]
    assert (tmp_path / "polymer_architecture.json").is_file()
    assert (tmp_path / "physical_cap_connection_audit.json").is_file()


def test_physical_cap_audit_flags_direct_carbonyl_carbon_junction(
    tmp_path: Path,
) -> None:
    write_copolymer_input_package(
        tmp_path,
        name="CARBONYL_CAP_TEST",
        cru=["[*]C(=O)OCCO[*]"],
        cu_charge=[0],
        resp_cap=["[CO[*],[*]C(=O)OC]"],
        starting_cap="[*]C(=O)OCCO",
        ending_cap="H",
        cus_per_chain=1,
    )

    import json

    audit = json.loads(
        (tmp_path / "physical_cap_connection_audit.json").read_text(
            encoding="utf-8"
        )
    )
    assert audit["accepted"] is True
    assert audit["production_chemistry_confirmation_required"] is True
    assert "carbonyl-C(=O)-C(=O)-carbonyl" in audit["starting"]["chemical_risk"]


def test_directional_resp_cap_audits_ester_for_amide_context_without_overriding_user(
    tmp_path: Path,
) -> None:
    summary = write_copolymer_input_package(
        tmp_path,
        name="RESP_CAP_CONTEXT_FAIL",
        cru=[
            "[*]C(=O)OCCO[*]",
            "[*]C(=O)NCCNC(=O)[*]",
        ],
        cu_charge=[0, 0],
        resp_cap=[
            "[CO[*],[*]C(=O)OC]",
            "[CO[*],[*]OC]",
        ],
        starting_cap="OCCO[*]",
        ending_cap="H",
        cus_per_chain=2,
    )

    import json

    audit = json.loads(
        (tmp_path / "directional_resp_cap_design_audit.json").read_text(
            encoding="utf-8"
        )
    )
    first_right = audit["entries"][0]["right"]
    assert first_right["attachment_element_matches_all_used_neighbor_contexts"] is True
    assert (
        first_right["first_shell_environment_matches_all_used_neighbor_contexts"]
        is False
    )
    assert first_right["validation_mode"] == "user_selected_context_mismatch"
    assert audit["accepted"] is True
    assert audit["first_shell_recommendation_met"] is False
    assert summary["chemical_input_accepted"] is True
    assert summary["passed"] is True


def test_directional_resp_cap_accepts_matching_amide_carbonyl_neighbor(
    tmp_path: Path,
) -> None:
    summary = write_copolymer_input_package(
        tmp_path,
        name="RESP_CAP_CONTEXT_PASS",
        cru=[
            "[*]C(=O)OCCO[*]",
            "[*]C(=O)NCCNC(=O)[*]",
        ],
        cu_charge=[0, 0],
        resp_cap=[
            "[CO[*],[*]C(=O)NC]",
            "[CO[*],[*]OC]",
        ],
        starting_cap="OCCO[*]",
        ending_cap="H",
        cus_per_chain=2,
    )

    import json

    audit = json.loads(
        (tmp_path / "directional_resp_cap_design_audit.json").read_text(
            encoding="utf-8"
        )
    )
    assert audit["accepted"] is True
    assert summary["chemical_input_accepted"] is True
    assert summary["passed"] is True


def test_minimal_one_carbon_resp_cap_is_accepted_for_saturated_carbon_backbone(
    tmp_path: Path,
) -> None:
    summary = write_copolymer_input_package(
        tmp_path,
        name="MINIMAL_HYDROCARBON_RESP_CAP",
        cru=["[*]C(c1ccccc1)C[*]"],
        cu_charge=[0],
        resp_cap=["[C[*]]"],
        starting_cap="H",
        ending_cap="H",
        cus_per_chain=3,
    )

    import json

    audit = json.loads(
        (tmp_path / "directional_resp_cap_design_audit.json").read_text(
            encoding="utf-8"
        )
    )
    entry = audit["entries"][0]
    assert audit["accepted"] is True
    assert entry["left"]["first_shell_environment_matches_all_used_neighbor_contexts"] is False
    assert entry["right"]["first_shell_environment_matches_all_used_neighbor_contexts"] is False
    assert entry["left"]["minimal_hydrocarbon_cap_accepted"] is True
    assert entry["right"]["minimal_hydrocarbon_cap_accepted"] is True
    assert entry["left"]["validation_mode"] == "user_selected_minimal_hydrocarbon_cap"
    assert summary["chemical_input_accepted"] is True
    assert summary["passed"] is True


def test_automatic_resp_cap_reproduces_directional_first_shell(
    tmp_path: Path,
) -> None:
    summary = write_copolymer_input_package(
        tmp_path,
        name="AUTO_RESP_CAP",
        cru=["[*]C(c1ccccc1)C[*]"],
        cu_charge=[0],
        resp_cap=None,
        auto_resp_cap=True,
        starting_cap="H",
        ending_cap="H",
        cus_per_chain=3,
        force_field_backend="ligpargen-full",
    )

    automatic = json.loads(
        (tmp_path / "automatic_resp_cap_assignment_audit.json").read_text(
            encoding="utf-8"
        )
    )
    normalized = json.loads(
        (tmp_path / "normalized_chemical_input.json").read_text(encoding="utf-8")
    )
    assert automatic["requested"] is True
    assert automatic["typing_confirmation_status"] == "pending_ligpargen_atom_typing"
    assert automatic["resolved_tokens"] == ["[CC[*:1],CC(C)[*:1]]"]
    assert normalized["resp_cap_assignment"]["source"] == (
        "automatic_first_shell_from_chain_connectivity"
    )
    assert summary["directional_resp_caps_first_shell_recommended"] is True
    assert summary["passed"] is True


def test_automatic_resp_cap_rejects_ambiguous_neighbor_environments(
    tmp_path: Path,
) -> None:
    architecture_spec = {
        "cru_groups": [["[*]CC[*]"], ["[*]OCC[*]"]],
        "repeat_counts": [2, 1],
    }
    with pytest.raises(ValueError, match="chemically different first-shell"):
        write_copolymer_input_package(
            tmp_path,
            name="AMBIGUOUS_AUTO_RESP_CAP",
            cru=["[*]CC[*]", "[*]OCC[*]"],
            cu_charge=[0, 0],
            resp_cap=None,
            auto_resp_cap=True,
            starting_cap="H",
            ending_cap="H",
            cus_per_chain=3,
            force_field_backend="ligpargen-full",
            architecture_spec=architecture_spec,
        )


def test_automatic_resp_cap_is_confirmed_by_ligpargen_projection(
    tmp_path: Path,
) -> None:
    automatic = {
        "accepted": True,
        "requested": True,
        "entries": [
            {
                "cu_library_index": 0,
                "left": {
                    "source_attachment_atom": "C02",
                    "source_port": 2,
                    "source_environment": {"attachment_element": "C"},
                    "neighbor_cu_library_indices": [0],
                    "cap": "CC[*:1]",
                },
                "right": {
                    "source_attachment_atom": "C01",
                    "source_port": 1,
                    "source_environment": {"attachment_element": "C"},
                    "neighbor_cu_library_indices": [0],
                    "cap": "CC(C)[*:1]",
                },
            }
        ],
    }
    (tmp_path / "automatic_resp_cap_assignment_audit.json").write_text(
        json.dumps(automatic), encoding="utf-8"
    )
    projection_dir = tmp_path / "ligpargen_full"
    projection_dir.mkdir()
    (projection_dir / "atom_projection.csv").write_text(
        "state,rtp_atom_name,ligpargen_type\n"
        "CU0_NORMAL,CPL,opls_135\n"
        "CU0_NORMAL,CPR,opls_136\n",
        encoding="utf-8",
    )

    confirmed = confirm_automatic_resp_caps_after_ligpargen(tmp_path)

    assert confirmed["accepted"] is True
    assert confirmed["typing_confirmation_accepted"] is True
    assert confirmed["typing_confirmation_status"] == (
        "confirmed_after_ligpargen_atom_typing"
    )
    assert len(confirmed["typing_confirmations"]) == 2


def test_automatic_resp_cap_confirmation_tracks_source_atom_after_rtp_rename(
    tmp_path: Path,
) -> None:
    automatic = {
        "accepted": True,
        "requested": True,
        "entries": [
            {
                "cu_library_index": 1,
                "left": {
                    "source_attachment_atom": "C08",
                    "source_port": 2,
                    "source_environment": {"attachment_element": "C"},
                    "neighbor_cu_library_indices": [9],
                    "cap": "CC[*:1]",
                },
                "right": {
                    "source_attachment_atom": "C01",
                    "source_port": 1,
                    "source_environment": {"attachment_element": "C"},
                    "neighbor_cu_library_indices": [2],
                    "cap": "CC(C)[*:1]",
                },
            }
        ],
    }
    (tmp_path / "automatic_resp_cap_assignment_audit.json").write_text(
        json.dumps(automatic), encoding="utf-8"
    )
    projection_dir = tmp_path / "ligpargen_full"
    projection_dir.mkdir()
    (projection_dir / "crosslinked_atom_projection.csv").write_text(
        "state,rtp_atom_name,source_atom,source_ligpargen_type\n"
        "CU9_NORMAL,CA4C,C_R1_CU9_C8,opls_140\n"
        "CU2_NORMAL,C8FD,C_R1_CU2_C1,opls_141\n",
        encoding="utf-8",
    )

    confirmed = confirm_automatic_resp_caps_after_ligpargen(tmp_path)

    assert confirmed["accepted"] is True
    assert confirmed["typing_confirmation_accepted"] is True
    assert [row["projection_occurrence_count"] for row in confirmed["typing_confirmations"]] == [1, 1]
