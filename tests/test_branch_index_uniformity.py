from crosspargen.v5_balanced_selector import _topology_uniformity_targets


def test_branch_targets_are_globally_exact_and_per_chain_tolerant() -> None:
    sites = [
        {
            "chain_index": chain,
            "cu_index_in_cru": branch,
        }
        for chain in range(6)
        for branch in range(1, 9)
        for _repeat in range(15)
    ]

    targets = _topology_uniformity_targets(
        sites,
        chain_count=6,
        endpoints_per_chain=24,
        eligible_branch_indices=tuple(range(1, 9)),
        tolerance=1,
    )

    assert {
        branch: row["target"] for branch, row in targets["global"].items()
    } == {branch: 18 for branch in range(1, 9)}
    assert all(
        row["lower"] == row["target"] == row["upper"]
        for row in targets["global"].values()
    )
    assert all(
        row["target"] == 3 and row["lower"] == 2 and row["upper"] == 4
        for chain_rows in targets["per_chain"].values()
        for row in chain_rows.values()
    )


def test_branch_target_remainders_rotate_between_equivalent_chains() -> None:
    sites = [
        {
            "chain_index": chain,
            "cu_index_in_cru": branch,
        }
        for chain in range(20)
        for branch in range(2, 9)
        for _repeat in range(15)
    ]

    targets = _topology_uniformity_targets(
        sites,
        chain_count=20,
        endpoints_per_chain=24,
        eligible_branch_indices=tuple(range(2, 9)),
        tolerance=1,
    )

    global_values = [
        row["target"] for row in targets["global"].values()
    ]
    assert sum(global_values) == 480
    assert max(global_values) - min(global_values) == 1
    assert sorted(global_values) == [68, 68, 68, 69, 69, 69, 69]
    assert all(
        sum(row["target"] for row in chain_rows.values()) == 24
        for chain_rows in targets["per_chain"].values()
    )
