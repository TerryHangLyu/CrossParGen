from __future__ import annotations

import json
from pathlib import Path

from crosspargen.cu_state_forcefield import _write_bonded_overlay_policy_audit


def test_default_bonded_overlay_policy_applies_no_parameters(tmp_path: Path) -> None:
    audit = _write_bonded_overlay_policy_audit(tmp_path)

    assert audit["policy"] == "native_gromacs_parameters_only"
    assert audit["applied"] is False
    assert audit["applied_row_count"] == 0
    assert audit["rows"] == []
    stored = json.loads((tmp_path / "bonded_parameter_overlay_audit.json").read_text())
    assert stored["classification"] == "no_parameter_overlay_applied"


def test_accepted_ligpargen_overlay_is_written_to_ffbonded(tmp_path: Path) -> None:
    package = tmp_path / "package"
    generated = package / "generated_forcefield"
    ff_dir = generated / "probe.ff"
    ff_dir.mkdir(parents=True)
    (ff_dir / "ffbonded.itp").write_text("[ bondtypes ]\n", encoding="utf-8")
    source = package / "ligpargen_provisional"
    source.mkdir()
    (source / "accepted_parameters.json").write_text(
        json.dumps(
            {
                "accepted": True,
                "caveat": "provisional",
                "candidate_rows": [{}],
                "rows": [
                    {
                        "kind": "proper",
                        "classes": "XPYN CT CT OS",
                        "function": 3,
                        "parameters": [1, 2, 3, 4, 5, 6],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )

    audit = _write_bonded_overlay_policy_audit(
        generated, package_dir=package, ff_dir=ff_dir
    )

    assert audit["applied"] is True
    assert audit["production_ready"] is False
    text = (ff_dir / "ffbonded.itp").read_text()
    assert "XPYN" in text
    assert "ligpargen_provisional_parameter" in text
