#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]
if str(PROJECT_DIR) not in sys.path:
    sys.path.insert(0, str(PROJECT_DIR))

from crosspargen.improper_topology_audit import audit


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compare RTP improper assignments with pdb2gmx topology output"
    )
    parser.add_argument("--rtp", type=Path, required=True)
    parser.add_argument("--topology", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--special-template", type=Path)
    parser.add_argument("--insertion-csv", type=Path)
    args = parser.parse_args()
    result = audit(
        args.rtp,
        args.topology,
        args.output,
        special_template_path=args.special_template,
        insertion_csv=args.insertion_csv,
    )
    print(json.dumps(result, indent=2, sort_keys=True))
    raise SystemExit(0 if result["accepted"] else 2)


if __name__ == "__main__":
    main()
