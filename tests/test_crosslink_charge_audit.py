from decimal import Decimal
from pathlib import Path

from crosspargen.crosslink_topology_gate import _topology_atom_charge_decimal


def test_topology_charge_uses_exact_decimal_accumulation(tmp_path: Path) -> None:
    topology = tmp_path / "topol.top"
    topology.write_text(
        "[ atoms ]\n"
        "1 CT 1 RES C1 1 0.100 12.011\n"
        "2 CT 1 RES C2 1 0.200 12.011\n"
        "3 CT 1 RES C3 1 -0.300 12.011\n"
        "[ bonds ]\n1 2 1\n",
        encoding="utf-8",
    )
    assert _topology_atom_charge_decimal(topology) == Decimal("0.000")
