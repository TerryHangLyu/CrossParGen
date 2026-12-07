from __future__ import annotations


DEFAULT_MIN_PAIR_COVERAGE = 40
DEFAULT_MIN_PARTNER_DEGREE = 7
DEFAULT_DRY2D_PAIR_CAP = 5


def effective_dry2d_pair_cap(chain_count: int, crosslinks: int) -> int:
    if chain_count < 2 or crosslinks < 1 or (2 * crosslinks) % chain_count:
        raise ValueError("dry2d pair capacity requires balanced interchain endpoint quotas")
    quota = 2 * crosslinks // chain_count
    return max(DEFAULT_DRY2D_PAIR_CAP, (quota + chain_count - 2) // (chain_count - 1))


def effective_topology_diversity_targets(
    *,
    chain_count: int,
    crosslinks: int,
    requested_min_pair_coverage: int = DEFAULT_MIN_PAIR_COVERAGE,
    requested_min_partner_degree: int = DEFAULT_MIN_PARTNER_DEGREE,
) -> dict[str, int]:
    """Return topology-diversity targets capped at reachable system-size limits."""
    if chain_count < 2:
        raise ValueError("Balanced interchain topology requires at least two chains")
    if crosslinks < 1:
        raise ValueError("Topology-diversity targets require at least one crosslink")
    if requested_min_pair_coverage < 0 or requested_min_partner_degree < 0:
        raise ValueError("Requested topology-diversity targets must be non-negative")

    maximum_pair_coverage = min(
        chain_count * (chain_count - 1) // 2,
        crosslinks,
    )
    endpoints_per_chain = 2 * crosslinks // chain_count
    maximum_partner_degree = min(chain_count - 1, endpoints_per_chain)
    return {
        "requested_min_pair_coverage": int(requested_min_pair_coverage),
        "maximum_pair_coverage": int(maximum_pair_coverage),
        "effective_min_pair_coverage": min(
            int(requested_min_pair_coverage),
            int(maximum_pair_coverage),
        ),
        "requested_min_partner_degree": int(requested_min_partner_degree),
        "maximum_partner_degree": int(maximum_partner_degree),
        "effective_min_partner_degree": min(
            int(requested_min_partner_degree),
            int(maximum_partner_degree),
        ),
    }
