from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Sequence, TypeVar


T = TypeVar("T")

ARCHITECTURE_SCHEMA_VERSION = 1


@dataclass(frozen=True)
class CRUBlockSpec:
    cru_index: int
    cu_library_indices: tuple[int, ...]
    repeat_count: int


def indexed_groups(
    raw_groups: Sequence[Sequence[str]] | None,
    *,
    option: str,
    convert: Callable[[str], T] = str,
) -> list[list[T]]:
    """Validate groups emitted by dynamic options such as ``--CRU0``."""

    if not raw_groups:
        return []
    parsed: dict[int, list[T]] = {}
    for raw_group in raw_groups:
        if len(raw_group) < 2:
            raise ValueError(f"{option} requires an index and at least one value.")
        try:
            index = int(raw_group[0])
        except ValueError as exc:
            raise ValueError(f"Invalid {option} index {raw_group[0]!r}.") from exc
        if index < 0:
            raise ValueError(f"{option} indices must be nonnegative.")
        if index in parsed:
            raise ValueError(f"Duplicate {option}{index} group.")
        try:
            parsed[index] = [convert(value) for value in raw_group[1:]]
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid value in {option}{index}: {raw_group[1:]!r}.") from exc
    expected = list(range(len(parsed)))
    observed = sorted(parsed)
    if observed != expected:
        raise ValueError(
            f"{option} indices must be contiguous from 0; observed {observed}."
        )
    return [parsed[index] for index in expected]


def flatten_groups(groups: Sequence[Sequence[T]]) -> list[T]:
    return [value for group in groups for value in group]


def make_block_specs(
    cru_groups: Sequence[Sequence[Any]], repeat_counts: Sequence[int]
) -> list[CRUBlockSpec]:
    if not cru_groups:
        raise ValueError("At least one CRU block is required.")
    if len(repeat_counts) != len(cru_groups):
        raise ValueError(
            f"--CRU-repeat has {len(repeat_counts)} values but {len(cru_groups)} "
            "CRU blocks were supplied."
        )
    if any(int(value) < 1 for value in repeat_counts):
        raise ValueError("Every --CRU-repeat value must be at least 1.")
    specs: list[CRUBlockSpec] = []
    offset = 0
    for cru_index, (group, repeat_count) in enumerate(
        zip(cru_groups, repeat_counts, strict=True)
    ):
        if not group:
            raise ValueError(f"CRU{cru_index} has no CUs.")
        indices = tuple(range(offset, offset + len(group)))
        specs.append(CRUBlockSpec(cru_index, indices, int(repeat_count)))
        offset += len(group)
    return specs


def build_explicit_architecture(
    block_specs: Sequence[CRUBlockSpec],
    *,
    cu_rows: Sequence[dict[str, Any]],
) -> dict[str, Any]:
    """Build the finite ordered chain architecture used by all downstream stages."""

    sequence: list[dict[str, Any]] = []
    block_rows: list[dict[str, Any]] = []
    junctions: list[dict[str, Any]] = []
    for block_index, spec in enumerate(block_specs):
        start = len(sequence)
        for repeat_index in range(spec.repeat_count):
            for cu_index_in_cru, library_index in enumerate(spec.cu_library_indices):
                sequence.append(
                    {
                        "chain_cu_index": len(sequence),
                        "block_index": block_index,
                        "cru_index": spec.cru_index,
                        "cru_repeat_index": repeat_index,
                        "cu_index_in_cru": cu_index_in_cru,
                        "cu_library_index": library_index,
                    }
                )
        stop = len(sequence)
        block_rows.append(
            {
                "block_index": block_index,
                "cru_index": spec.cru_index,
                "repeat_count": spec.repeat_count,
                "cu_library_indices": list(spec.cu_library_indices),
                "cu_count_per_cru": len(spec.cu_library_indices),
                "chain_cu_start": start,
                "chain_cu_stop_exclusive": stop,
                "expanded_cu_count": stop - start,
            }
        )
        if block_index:
            junctions.append(
                {
                    "junction_index": block_index - 1,
                    "left_block_index": block_index - 1,
                    "right_block_index": block_index,
                    "left_chain_cu_index": start - 1,
                    "right_chain_cu_index": start,
                    "left_cu_library_index": sequence[start - 1]["cu_library_index"],
                    "right_cu_library_index": sequence[start]["cu_library_index"],
                }
            )

    if not sequence:
        raise ValueError("Expanded polymer architecture is empty.")
    for index, instance in enumerate(sequence):
        library_index = int(instance["cu_library_index"])
        if library_index >= len(cu_rows):
            raise ValueError(
                f"Architecture references missing CU library index {library_index}."
            )
        instance["left_neighbor_cu_library_index"] = (
            None if index == 0 else sequence[index - 1]["cu_library_index"]
        )
        instance["right_neighbor_cu_library_index"] = (
            None if index == len(sequence) - 1 else sequence[index + 1]["cu_library_index"]
        )
        instance["terminal_state"] = (
            "START" if index == 0 else "END" if index == len(sequence) - 1 else "NORMAL"
        )
        instance["branch_eligible"] = bool(cu_rows[library_index]["branch_eligible"])

    return {
        "schema_version": ARCHITECTURE_SCHEMA_VERSION,
        "mode": "ordered_multiblock",
        "cu_library_count": len(cu_rows),
        "blocks": block_rows,
        "block_junctions": junctions,
        "expanded_sequence": sequence,
        "cus_per_chain": len(sequence),
        "start_cu_library_index": sequence[0]["cu_library_index"],
        "end_cu_library_index": sequence[-1]["cu_library_index"],
    }


def build_legacy_architecture(
    *,
    cu_rows: Sequence[dict[str, Any]],
    cus_per_chain: int | None,
) -> dict[str, Any]:
    """Represent old single-CRU input without changing its public semantics."""

    result: dict[str, Any] = {
        "schema_version": ARCHITECTURE_SCHEMA_VERSION,
        "mode": "legacy_single_cru",
        "cu_library_count": len(cu_rows),
        "blocks": [
            {
                "block_index": 0,
                "cru_index": 0,
                "repeat_count": None,
                "cu_library_indices": list(range(len(cu_rows))),
                "cu_count_per_cru": len(cu_rows),
            }
        ],
        "block_junctions": [],
        "expanded_sequence": [],
        "cus_per_chain": cus_per_chain,
        "start_cu_library_index": 0,
        "end_cu_library_index": len(cu_rows) - 1,
    }
    if cus_per_chain is None:
        return result
    if cus_per_chain % len(cu_rows):
        raise ValueError(
            "cus_per_chain must be an integer multiple of the CUs per CRU "
            f"({len(cu_rows)})"
        )
    repeats = cus_per_chain // len(cu_rows)
    explicit = build_explicit_architecture(
        [CRUBlockSpec(0, tuple(range(len(cu_rows))), repeats)], cu_rows=cu_rows
    )
    explicit["mode"] = "legacy_single_cru"
    explicit["blocks"][0]["repeat_count"] = repeats
    return explicit


def architecture_cu_sequence(normalized: dict[str, Any]) -> list[int]:
    architecture = normalized.get("architecture") or {}
    sequence = architecture.get("expanded_sequence") or []
    return [int(row["cu_library_index"]) for row in sequence]
