#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from crosspargen.crosslink_topology_gate import run_topology_gate


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the generalized specbond/topology/counterion gate")
    parser.add_argument("--system", required=True)
    parser.add_argument("--package", type=Path, required=True)
    parser.add_argument("--reaction-audit", type=Path, required=True)
    parser.add_argument("--gmx", default="gmx")
    args = parser.parse_args()
    audit = run_topology_gate(
        package_dir=args.package,
        reaction_audit_path=args.reaction_audit,
        gmx_executable=args.gmx,
        system=args.system,
    )
    print(
        f"success={audit['success']} neutral_charge={audit['neutralized_total_charge_e']} "
        f"counterions={audit['counterion_count']}"
    )


if __name__ == "__main__":
    main()
