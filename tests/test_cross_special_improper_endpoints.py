from __future__ import annotations

import csv
import json
from pathlib import Path

from crosspargen.dry2d_integrated import (
    _apply_cu_state_cross_special_bond_impropers,
)


def test_legacy_cross_special_impropers_restore_linker_endpoint_identity(
    tmp_path: Path,
) -> None:
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ atoms ]
1 LP_C1 1 B02 C24 1 0.0 12.011
2 LP_N1 1 B02 N21 1 0.0 14.007
3 LP_C2 1 B02 C23 1 0.0 12.011
4 LP_X1 2 XLK CX1 2 0.0 12.011
5 LP_C3 3 B02 C24 3 0.0 12.011
6 LP_N2 3 B02 N21 3 0.0 14.007
7 LP_C4 3 B02 C23 3 0.0 12.011
8 LP_X2 4 XLK CX16 4 0.0 12.011
[ system ]
test
""",
        encoding="ascii",
    )
    insertion = tmp_path / "insertion.csv"
    fields = [
        "link_id",
        "side",
        "polymer_residue_number",
        "polymer_residue_name",
        "polymer_atom_name",
        "linker_residue_number",
        "linker_residue_name",
        "linker_atom_name",
        "linker_atom_serial",
    ]
    with insertion.open("w", encoding="ascii", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(
            [
                {
                    "link_id": 0,
                    "side": "A",
                    "polymer_residue_number": 1,
                    "polymer_residue_name": "B02",
                    "polymer_atom_name": "N21",
                    "linker_residue_number": 2,
                    "linker_residue_name": "XLK",
                    "linker_atom_name": "CX1",
                    "linker_atom_serial": 4,
                },
                {
                    "link_id": 0,
                    "side": "B",
                    "polymer_residue_number": 3,
                    "polymer_residue_name": "B02",
                    "polymer_atom_name": "N21",
                    "linker_residue_number": 4,
                    "linker_residue_name": "XLK",
                    "linker_atom_name": "CX16",
                    "linker_atom_serial": 8,
                },
            ]
        )
    template_path = tmp_path / "templates.json"
    common = {
        "target_state": "CU2_BRANCH",
        "gromacs_residue_name": "B02",
        "center": "N21",
        "function": 4,
        "parameters": [180.0, 0.0, 2.0],
        "macro": "",
        "chemical_class": "academic_opls_cross_special_bond_improper",
        "parameter_source": "LigParGen/BOSS",
    }
    template_path.write_text(
        json.dumps(
            {
                "templates": [
                    {**common, "atoms": ["C24", "N21", "C23", "<SPECIAL_BOND_ATOM>"]},
                    {**common, "atoms": ["<SPECIAL_BOND_ATOM>", "N21", "C24", "C23"]},
                ]
            }
        ),
        encoding="ascii",
    )
    special_path = tmp_path / "cross_special_bond_parameters.json"
    special_path.write_text(
        json.dumps(
            {
                "rows": [
                    {
                        "kind": "improper",
                        "atom_refs": [["CU2_BRANCH", "C24"], ["CU2_BRANCH", "N21"], ["CU2_BRANCH", "C23"], ["XLINK", "CX1"]],
                        "key_atom_refs": [["CU2_BRANCH", "C23"], ["CU2_BRANCH", "N21"], ["CU2_BRANCH", "C24"], ["XLINK", "CX1"]],
                        "function": 4,
                        "parameters": [180.0, 0.0, 2.0],
                    },
                    {
                        "kind": "improper",
                        "atom_refs": [["XLINK", "CX16"], ["CU2_BRANCH", "N21"], ["CU2_BRANCH", "C24"], ["CU2_BRANCH", "C23"]],
                        "key_atom_refs": [["CU2_BRANCH", "C23"], ["CU2_BRANCH", "N21"], ["CU2_BRANCH", "C24"], ["XLINK", "CX16"]],
                        "function": 4,
                        "parameters": [180.0, 0.0, 2.0],
                    },
                ]
            }
        ),
        encoding="ascii",
    )

    audit = _apply_cu_state_cross_special_bond_impropers(
        topology,
        insertion,
        template_path,
        tmp_path / "audit.json",
        special_parameter_path=special_path,
    )

    assert audit["accepted"] is True
    assert audit["legacy_endpoint_identity_restored"] == 2
    assert audit["added_count"] == 2
    assert [row["source_linker_atom_name"] for row in audit["rows"]] == [
        "CX1",
        "CX16",
    ]
    assert len(audit["allowed_non_rtp_interactions"]) == 2
