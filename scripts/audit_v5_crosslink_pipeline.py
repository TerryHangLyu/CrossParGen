from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
from typing import Any

from crosspargen.audit import read_json, utc_timestamp, write_json


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _check(name: str, passed: bool, observed: Any, required: Any) -> dict[str, Any]:
    return {
        "name": name,
        "passed": bool(passed),
        "observed": observed,
        "required": required,
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Create a concise selector/reaction/topology regression audit."
    )
    parser.add_argument("--selector-audit", type=Path, required=True)
    parser.add_argument("--reaction-audit", type=Path, required=True)
    parser.add_argument("--topology-audit", type=Path, required=True)
    parser.add_argument("--replay-selected-pairs", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--expected-crosslinks", type=int, default=120)
    args = parser.parse_args()

    selector_path = args.selector_audit.resolve()
    reaction_path = args.reaction_audit.resolve()
    topology_path = args.topology_audit.resolve()
    selector = read_json(selector_path)
    reaction = read_json(reaction_path)
    topology = read_json(topology_path)
    charged = topology.get("charged_topology_gate", {})
    specbond = charged.get("specbond_check", {})
    impropers = charged.get("improper_expected_vs_written", {})
    cross_impropers = charged.get("cross_special_bond_improper_augmentation", {})
    expected_links = args.expected_crosslinks
    expected_endpoints = 2 * expected_links

    checks = [
        _check("selector_accepted", selector.get("accepted") is True, selector.get("accepted"), True),
        _check("selected_links", selector.get("selected_link_count") == expected_links, selector.get("selected_link_count"), expected_links),
        _check("selected_endpoints", selector.get("selected_endpoint_count") == expected_endpoints, selector.get("selected_endpoint_count"), expected_endpoints),
        _check("chain_endpoint_cv", float(selector.get("chain_endpoint_cv", 1.0)) <= 1.0e-12, selector.get("chain_endpoint_cv"), "<=1e-12"),
        _check("chain_pair_coverage", int(selector.get("chain_pair_coverage", 0)) >= 40, selector.get("chain_pair_coverage"), ">=40"),
        _check("min_partner_degree", int(selector.get("min_partner_degree", 0)) >= 7, selector.get("min_partner_degree"), ">=7"),
        _check("chain_pair_max", int(selector.get("chain_pair_max", 999)) <= 5, selector.get("chain_pair_max"), "<=5"),
        _check("sequence_spacing", int(selector.get("minimum_selected_sequence_spacing", 0)) >= 3, selector.get("minimum_selected_sequence_spacing"), ">=3"),
        _check("no_same_chain", selector.get("same_chain_count") == 0, selector.get("same_chain_count"), 0),
        _check("no_duplicate_endpoints", selector.get("duplicate_endpoint_count") == 0, selector.get("duplicate_endpoint_count"), 0),
        _check("xy_only_pbc", selector.get("pbc_dimensions") == "xy" and selector.get("z_periodic_crosslinks_allowed") is False, {"pbc_dimensions": selector.get("pbc_dimensions"), "z_periodic_crosslinks_allowed": selector.get("z_periodic_crosslinks_allowed")}, {"pbc_dimensions": "xy", "z_periodic_crosslinks_allowed": False}),
        _check("reaction_success", reaction.get("success") is True, reaction.get("success"), True),
        _check("reaction_links", reaction.get("crosslink_count") == expected_links, reaction.get("crosslink_count"), expected_links),
        _check("reaction_state_changes", reaction.get("state_change_count") == expected_endpoints, reaction.get("state_change_count"), expected_endpoints),
        _check("reaction_linker_residues", reaction.get("linker_residue_count") == expected_links, reaction.get("linker_residue_count"), expected_links),
        _check("reaction_endpoint_placement", float(reaction.get("max_endpoint_distance_error_A", 999.0)) <= 1.0e-6, reaction.get("max_endpoint_distance_error_A"), "<=1e-6 A"),
        _check("topology_gate_success", topology.get("success") is True, topology.get("success"), True),
        _check("pdb2gmx", charged.get("pdb2gmx_returncode") == 0, charged.get("pdb2gmx_returncode"), 0),
        _check("charged_grompp", charged.get("grompp_returncode") == 0, charged.get("grompp_returncode"), 0),
        _check("missing_parameters", charged.get("missing_params") == 0 and topology.get("neutralized_missing_params") == 0, {"charged": charged.get("missing_params"), "neutralized": topology.get("neutralized_missing_params")}, 0),
        _check("special_bonds", specbond.get("passed") is True and specbond.get("matched") == expected_endpoints and specbond.get("missing") == 0, {"passed": specbond.get("passed"), "matched": specbond.get("matched"), "missing": specbond.get("missing")}, {"matched": expected_endpoints, "missing": 0}),
        _check("crosslink_impropers", cross_impropers.get("accepted") is True and cross_impropers.get("added_count") == expected_endpoints and cross_impropers.get("failure_count") == 0, {"accepted": cross_impropers.get("accepted"), "added": cross_impropers.get("added_count"), "failed": cross_impropers.get("failure_count")}, {"added": expected_endpoints, "failed": 0}),
        _check("all_impropers", impropers.get("accepted") is True and impropers.get("missing_count") == 0 and impropers.get("unexpected_count") == 0, {"accepted": impropers.get("accepted"), "written": impropers.get("written_function1_improper_count"), "missing": impropers.get("missing_count"), "unexpected": impropers.get("unexpected_count")}, {"missing": 0, "unexpected": 0}),
        _check("counterions", topology.get("counterion_count") == expected_endpoints and topology.get("counterion_insertion", {}).get("passed") is True, {"count": topology.get("counterion_count"), "passed": topology.get("counterion_insertion", {}).get("passed")}, {"count": expected_endpoints, "passed": True}),
        _check("neutralized_grompp", topology.get("neutralized_grompp_returncode") == 0, topology.get("neutralized_grompp_returncode"), 0),
        _check("neutral_charge", abs(float(topology.get("neutralized_total_charge_e", 999.0))) <= 1.0e-4, topology.get("neutralized_total_charge_e"), "abs <=1e-4 e"),
    ]

    selected_pairs = Path(selector["selected_pairs"]).resolve()
    replay: dict[str, Any] = {"requested": False}
    if args.replay_selected_pairs:
        replay_path = args.replay_selected_pairs.resolve()
        original_sha = _sha256(selected_pairs)
        replay_sha = _sha256(replay_path)
        replay = {
            "requested": True,
            "original": str(selected_pairs),
            "replay": str(replay_path),
            "original_sha256": original_sha,
            "replay_sha256": replay_sha,
            "identical": original_sha == replay_sha,
        }
        checks.append(_check("deterministic_replay", replay["identical"], replay_sha, original_sha))

    failed = [row["name"] for row in checks if not row["passed"]]
    output = {
        "created_at": utc_timestamp(),
        "phase": "v5_balanced_selector_reaction_topology_regression",
        "success": not failed,
        "expected_crosslinks": expected_links,
        "selector_audit": str(selector_path),
        "reaction_audit": str(reaction_path),
        "topology_audit": str(topology_path),
        "deterministic_replay": replay,
        "checks": checks,
        "passed_check_count": len(checks) - len(failed),
        "failed_check_count": len(failed),
        "failed_checks": failed,
        "geometry_scope": {
            "raw_post_reaction_structure": True,
            "soft_cleanup_completed": False,
            "note": "Topology readiness is proven; final geometric acceptance requires the existing CrossParGen cleanup loop.",
        },
    }
    write_json(args.output.resolve(), output)
    print(f"success={output['success']}")
    print(f"passed_checks={output['passed_check_count']}")
    print(f"failed_checks={output['failed_checks']}")
    return 0 if output["success"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
