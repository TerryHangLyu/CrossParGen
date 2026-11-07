from __future__ import annotations

import math


BULK3D_PAIR_RULE_VERSION = "bulk3d_pair_capacity_v1"


def bulk3d_pair_contract(
    *,
    chains: int,
    crosslinks: int,
    eligible_sites_per_chain: int | None = None,
    default_pair_cap: int = 5,
    default_pair_coverage: int = 40,
    default_partner_degree: int = 7,
    strict_pair_cap: int | None = None,
) -> dict[str, int | str | None]:
    """Resolve scale-aware defaults; never relax an explicitly strict cap."""

    if chains < 2 or crosslinks < 1:
        raise ValueError("bulk3d_pair_config_infeasible: need at least two chains and one crosslink")
    if min(default_pair_cap, default_pair_coverage, default_partner_degree) < 1:
        raise ValueError("bulk3d_pair_config_infeasible: pair defaults must be positive")
    if strict_pair_cap is not None and strict_pair_cap < 1:
        raise ValueError("bulk3d_pair_config_infeasible: strict pair cap must be positive")
    if 2 * crosslinks % chains:
        raise ValueError("bulk3d_pair_config_infeasible: equal endpoint quota is not integral")

    quota = 2 * crosslinks // chains
    if eligible_sites_per_chain is not None and quota > eligible_sites_per_chain:
        raise ValueError(
            "bulk3d_pair_config_infeasible: endpoint quota exceeds eligible sites per chain"
        )
    possible_pairs = chains * (chains - 1) // 2
    coverage = min(default_pair_coverage, crosslinks, possible_pairs)
    degree = min(default_partner_degree, chains - 1, quota)
    coverage = max(coverage, math.ceil(chains * degree / 2))
    if coverage > min(crosslinks, possible_pairs):
        raise ValueError("bulk3d_pair_config_infeasible: pair coverage/partner degree exceeds mathematical maximum")
    minimum_capacity_cap = math.ceil(crosslinks / coverage)
    pair_cap = (
        strict_pair_cap
        if strict_pair_cap is not None
        else max(default_pair_cap, minimum_capacity_cap)
    )
    if crosslinks > possible_pairs * pair_cap or quota > (chains - 1) * pair_cap:
        raise ValueError(
            "bulk3d_pair_config_infeasible: requested crosslinks/endpoint quota "
            f"exceed {possible_pairs} chain pairs with strict cap {pair_cap}"
            if strict_pair_cap is not None
            else "bulk3d_pair_config_infeasible: chain-pair capacity exceeded"
        )
    return {
        "rule_version": BULK3D_PAIR_RULE_VERSION,
        "chains": chains,
        "crosslinks": crosslinks,
        "eligible_sites_per_chain": eligible_sites_per_chain,
        "endpoints_per_chain": quota,
        "possible_chain_pairs": possible_pairs,
        "requested_pair_cap": strict_pair_cap,
        "default_pair_cap": default_pair_cap,
        "effective_pair_cap": pair_cap,
        "pair_cap_reason": "explicit_strict" if strict_pair_cap is not None else (
            "capacity_scaled" if pair_cap > default_pair_cap else "default"
        ),
        "minimum_capacity_cap": minimum_capacity_cap,
        "requested_pair_coverage": default_pair_coverage,
        "effective_pair_coverage": coverage,
        "requested_partner_degree": default_partner_degree,
        "effective_partner_degree": degree,
    }
