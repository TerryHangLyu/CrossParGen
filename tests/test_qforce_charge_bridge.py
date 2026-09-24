from pathlib import Path

from crosspargen.qforce_charge_bridge import make_qforce_charge_bridge


def test_qforce_charge_bridge_preserves_values_and_charge(tmp_path: Path) -> None:
    source = tmp_path / "model.pc_resp"
    source.write_text(
        "2\n# charges\nQ 0.25 0 0 0\nQ -0.25 0 0 1\n", encoding="utf-8"
    )
    audit = make_qforce_charge_bridge(
        source,
        tmp_path / "ext_q",
        tmp_path / "model_charge.pc_chelpg",
        expected_charge=0.0,
    )
    assert audit["accepted"] is True
    assert audit["charge_sum"] == 0.0


def test_qforce_charge_bridge_rejects_wrong_charge(tmp_path: Path) -> None:
    source = tmp_path / "model.pc_resp"
    source.write_text("1\n# charges\nQ 0.25 0 0 0\n", encoding="utf-8")
    audit = make_qforce_charge_bridge(
        source,
        tmp_path / "ext_q",
        tmp_path / "model_charge.pc_chelpg",
        expected_charge=0.0,
    )
    assert audit["accepted"] is False
    assert audit["checks"]["net_charge_matches"] is False
