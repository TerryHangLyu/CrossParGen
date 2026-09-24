from __future__ import annotations

import re


def polymer_port_name(element: str, side: str) -> str:
    """Return an element-preserving PDB/GROMACS polymer port atom name."""
    symbol = element.strip()
    if not re.fullmatch(r"[A-Za-z]{1,2}", symbol):
        raise ValueError(f"Invalid port element: {element!r}")
    direction = {"left": "L", "right": "R"}.get(side.lower())
    if direction is None:
        raise ValueError(f"Invalid polymer port side: {side!r}")
    name = f"{symbol.upper()}P{direction}"
    if len(name) > 4:
        raise ValueError(f"Polymer port name exceeds the PDB four-character limit: {name}")
    return name
