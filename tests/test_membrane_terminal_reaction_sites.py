from __future__ import annotations

import pytest

from crosspargen.membrane_builder import (
    _all_eligible_endpoints,
    _balanced_endpoints,
)


def test_all_eligible_endpoints_excludes_absolute_chain_terminals() -> None:
    rows = _all_eligible_endpoints(
        chain_count=2,
        cus_per_chain=6,
        cu_count_per_cru=1,
        branch_indices=[0],
    )

    assert {row["cu_index_in_chain"] for row in rows} == {1, 2, 3, 4}


def test_balanced_fallback_never_selects_absolute_chain_terminals() -> None:
    rows = _balanced_endpoints(
        chain_count=2,
        cus_per_chain=6,
        cu_count_per_cru=1,
        branch_indices=[0],
        crosslinks=2,
    )

    assert rows
    assert all(row["cu_index_in_chain"] not in {0, 5} for row in rows)


def test_terminal_only_reaction_space_fails_closed() -> None:
    with pytest.raises(ValueError, match="more branch endpoints than available"):
        _balanced_endpoints(
            chain_count=2,
            cus_per_chain=2,
            cu_count_per_cru=1,
            branch_indices=[0],
            crosslinks=1,
        )
