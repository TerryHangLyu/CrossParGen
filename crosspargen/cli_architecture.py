from __future__ import annotations

import argparse

from .polymer_architecture import flatten_groups, indexed_groups, make_block_specs


def prepare_copolymer_architecture_args(
    args: argparse.Namespace,
) -> dict[str, object] | None:
    """Normalize legacy and indexed multiblock CLI fields before chemistry parsing."""

    explicit_resp_caps = bool(
        getattr(args, "resp_cap", None)
        or getattr(args, "resp_cap_blocks", None)
    )
    backend = getattr(args, "force_field_backend", "gromacs-oplsaa")
    automatic_backend = (
        backend in {"ligpargen-full", "boss-direct"}
        and getattr(args, "ligpargen_charge_source", "resp") == "resp"
    )
    explicit_auto_request = bool(getattr(args, "auto_resp_cap", False))
    if explicit_auto_request and not automatic_backend:
        raise ValueError(
            "--auto-resp-cap currently requires --force-field-backend "
            "ligpargen-full or boss-direct with RESP charge source."
        )
    if explicit_auto_request and explicit_resp_caps:
        raise ValueError("Do not combine --auto-resp-cap with explicit --resp-cap values.")
    args.auto_resp_cap = automatic_backend and not explicit_resp_caps

    cru_groups = indexed_groups(
        getattr(args, "cru_blocks", None), option="--CRU", convert=str
    )
    if not cru_groups:
        if getattr(args, "branching_index_blocks", None):
            raise ValueError(
                "Indexed --branching-indexN requires indexed --CRUN input."
            )
        if not args.cru:
            raise ValueError("Supply --CRU or indexed --CRU0/--CRU1 blocks.")
        if args.cu_charge is None:
            raise ValueError("Legacy --CRU input requires --CU-charge.")
        if getattr(args, "cru_repeat", None):
            raise ValueError("--CRU-repeat is only valid with indexed --CRU0/--CRU1 input.")
        if not args.auto_resp_cap:
            args.resp_cap = args.resp_cap or ["CH3"]
        return None
    if args.cru:
        raise ValueError("Do not combine legacy --CRU with indexed --CRU0/--CRU1 input.")

    repeats = list(getattr(args, "cru_repeat", None) or [])
    specs = make_block_specs(cru_groups, repeats)
    charge_groups = indexed_groups(
        getattr(args, "cu_charge_blocks", None), option="--CU-charge", convert=int
    )
    if charge_groups:
        if args.cu_charge is not None:
            raise ValueError(
                "Do not combine --CU-charge with indexed --CU-charge0/--CU-charge1."
            )
        if len(charge_groups) != len(cru_groups):
            raise ValueError("Supply one indexed --CU-chargeN group for every --CRUN group.")
        for index, (charges, group) in enumerate(zip(charge_groups, cru_groups, strict=True)):
            if len(charges) != len(group):
                raise ValueError(
                    f"--CU-charge{index} has {len(charges)} values but --CRU{index} "
                    f"contains {len(group)} CUs."
                )
        args.cu_charge = flatten_groups(charge_groups)
    elif args.cu_charge is not None:
        if len(args.cu_charge) != sum(len(group) for group in cru_groups):
            raise ValueError(
                "Flat --CU-charge must have one value per CU across all indexed CRUs."
            )
        charge_groups = []
        offset = 0
        for group in cru_groups:
            charge_groups.append(list(args.cu_charge[offset : offset + len(group)]))
            offset += len(group)
    else:
        raise ValueError(
            "Indexed CRU input requires --CU-charge0/--CU-charge1 groups or one flat --CU-charge."
        )

    branching_groups_raw = indexed_groups(
        getattr(args, "branching_index_blocks", None),
        option="--branching-index",
        convert=str,
    )
    branching_groups: list[list[int]] = []
    if branching_groups_raw:
        if getattr(args, "branching_index", None) is not None:
            raise ValueError(
                "Do not combine flat --branching-index with indexed "
                "--branching-index0/--branching-index1 input."
            )
        if len(branching_groups_raw) != len(cru_groups):
            raise ValueError(
                "Supply one indexed --branching-indexN declaration for every "
                "indexed --CRUN block; use 'none' for blocks without reactive CUs."
            )
        flattened_indices: list[int] = []
        offset = 0
        for block_index, (tokens, group) in enumerate(
            zip(branching_groups_raw, cru_groups, strict=True)
        ):
            lowered = [token.lower() for token in tokens]
            if "none" in lowered:
                if len(tokens) != 1:
                    raise ValueError(
                        f"--branching-index{block_index} none must be used alone."
                    )
                local_indices: list[int] = []
            else:
                try:
                    local_indices = [int(token) for token in tokens]
                except ValueError as exc:
                    raise ValueError(
                        f"--branching-index{block_index} values must be local "
                        "zero-based integers or the single token 'none'."
                    ) from exc
                if len(set(local_indices)) != len(local_indices):
                    raise ValueError(
                        f"--branching-index{block_index} contains duplicate local indices."
                    )
                invalid = [
                    index for index in local_indices if not 0 <= index < len(group)
                ]
                if invalid:
                    raise ValueError(
                        f"--branching-index{block_index} local indices {invalid} are "
                        f"outside this CRU block's CU range 0..{len(group) - 1}."
                    )
            branching_groups.append(local_indices)
            flattened_indices.extend(offset + index for index in local_indices)
            offset += len(group)
        args.branching_index = flattened_indices or None

    resp_groups = indexed_groups(
        getattr(args, "resp_cap_blocks", None), option="--resp-cap", convert=str
    )
    if resp_groups:
        if args.resp_cap is not None:
            raise ValueError("Do not combine --resp-cap with indexed --resp-cap0/--resp-cap1.")
        if len(resp_groups) != len(cru_groups):
            raise ValueError("Supply one indexed --resp-capN group for every --CRUN group.")
        for index, (caps, group) in enumerate(zip(resp_groups, cru_groups, strict=True)):
            if len(caps) != len(group):
                raise ValueError(
                    f"--resp-cap{index} has {len(caps)} values but --CRU{index} "
                    f"contains {len(group)} CUs."
                )
        args.resp_cap = flatten_groups(resp_groups)
    elif not args.auto_resp_cap:
        args.resp_cap = args.resp_cap or ["CH3"]

    args.cru = flatten_groups(cru_groups)
    derived_cus_per_chain = sum(
        len(group) * spec.repeat_count
        for group, spec in zip(cru_groups, specs, strict=True)
    )
    if args.cus_per_chain is not None and args.cus_per_chain != derived_cus_per_chain:
        raise ValueError(
            f"--cus-per-chain {args.cus_per_chain} conflicts with the indexed CRU "
            f"architecture, which expands to {derived_cus_per_chain} CUs."
        )
    args.cus_per_chain = derived_cus_per_chain
    return {
        "mode": "ordered_multiblock",
        "cru_groups": [list(group) for group in cru_groups],
        "repeat_counts": [spec.repeat_count for spec in specs],
        "cu_charge_groups": [list(group) for group in charge_groups],
        "resp_cap_groups": [list(group) for group in resp_groups],
        "branching_index_groups": branching_groups,
        "branching_index_input_mode": (
            "indexed_cru_local" if branching_groups_raw else "flattened_cu_library"
        ),
    }
