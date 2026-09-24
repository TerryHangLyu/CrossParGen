from __future__ import annotations

import json
from pathlib import Path

from crosspargen.cu_state_bonded_coverage import (
    _ligpargen_provisional_rows,
    resolve_parameter,
)


def test_accepted_provisional_row_uses_the_common_coverage_resolver(
    tmp_path: Path,
) -> None:
    root = tmp_path / "ligpargen_provisional"
    root.mkdir()
    (root / "accepted_parameters.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "rows": [
                    {
                        "kind": "proper",
                        "classes": "XPYN CT CT OS",
                        "function": 3,
                        "parameters": [1, 2, 3, 4, 5, 6],
                        "parameter_source": "probe.gmx.itp",
                    }
                ],
            }
        ),
        encoding="utf-8",
    )

    rows, audit = _ligpargen_provisional_rows(tmp_path)
    selected, matches, ambiguous = resolve_parameter(
        "proper", ("XPYN", "CT", "CT", "OS"), rows
    )

    assert audit["accepted"] is True
    assert selected is not None
    assert selected.provenance_class == "ligpargen_provisional_parameter"
    assert len(matches) == 1
    assert ambiguous is False
