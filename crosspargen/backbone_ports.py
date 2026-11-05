from __future__ import annotations

from dataclasses import dataclass
from typing import Any


BACKBONE_INTERFACE_SCHEMA = "crosspargen.backbone_interface/v1"


@dataclass(frozen=True)
class BackboneInterface:
    port_count: int
    width: int
    left_ports: tuple[int, ...]
    right_ports: tuple[int, ...]
    connection_pairs: tuple[tuple[int, int], ...]

    def to_payload(self) -> dict[str, Any]:
        return {
            "schema": BACKBONE_INTERFACE_SCHEMA,
            "port_count": self.port_count,
            "interface_width": self.width,
            "left_port_maps": list(self.left_ports),
            "right_port_maps": list(self.right_ports),
            "inter_residue_port_pairs": [
                {
                    "previous_residue_right_port": right,
                    "next_residue_left_port": left,
                }
                for right, left in self.connection_pairs
            ],
            "pairing_policy": "ordered_half_offset",
        }


def derive_backbone_interface(port_count: int) -> BackboneInterface:
    """Derive the deterministic left/right interface encoded by CRU maps.

    For ``2k`` contiguous maps, ``1..k`` are the left interface and
    ``k+1..2k`` are the right interface.  Adjacent residues connect
    ``k+i -> i`` for every ``i`` in ``1..k``.
    """

    if port_count < 2:
        raise ValueError(
            "A polymer CRU requires at least two backbone ports; "
            f"found {port_count}."
        )
    if port_count % 2:
        raise ValueError(
            "A multi-edge polymer CRU requires an even number of backbone "
            f"ports; found {port_count}."
        )
    width = port_count // 2
    left = tuple(range(1, width + 1))
    right = tuple(range(width + 1, port_count + 1))
    return BackboneInterface(
        port_count=port_count,
        width=width,
        left_ports=left,
        right_ports=right,
        connection_pairs=tuple(zip(right, left, strict=True)),
    )


def adjacent_backbone_connections(
    left_instance: str,
    left_port_count: int,
    right_instance: str,
    right_port_count: int,
    source: str,
) -> list[tuple[str, int, str, int, str]]:
    left = derive_backbone_interface(left_port_count)
    right = derive_backbone_interface(right_port_count)
    if left.width != right.width:
        raise ValueError(
            "Adjacent CRUs have incompatible backbone-interface widths: "
            f"{left_instance}={left.width}, {right_instance}={right.width}."
        )
    return [
        (left_instance, left_port, right_instance, right_port, source)
        for left_port, right_port in zip(
            left.right_ports, right.left_ports, strict=True
        )
    ]
