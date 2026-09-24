from __future__ import annotations

import pytest

from crosspargen.port_naming import polymer_port_name


@pytest.mark.parametrize(
    ("element", "left", "right"),
    [
        ("C", "CPL", "CPR"),
        ("N", "NPL", "NPR"),
        ("O", "OPL", "OPR"),
        ("Si", "SIPL", "SIPR"),
    ],
)
def test_polymer_port_name_preserves_element(
    element: str, left: str, right: str
) -> None:
    assert polymer_port_name(element, "left") == left
    assert polymer_port_name(element, "right") == right


def test_polymer_port_name_rejects_unknown_side() -> None:
    with pytest.raises(ValueError, match="side"):
        polymer_port_name("C", "middle")


def test_polymer_port_name_rejects_non_element_token() -> None:
    with pytest.raises(ValueError, match="element"):
        polymer_port_name("carbon", "left")
