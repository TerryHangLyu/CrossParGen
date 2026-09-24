from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


def _read_orca_point_charge_xyz(path: Path) -> list[float]:
    lines = path.read_text(encoding="utf-8").splitlines()
    count = int(lines[0].strip())
    rows = [line.split() for line in lines[2 : 2 + count]]
    if len(rows) != count or any(len(row) < 2 for row in rows):
        raise ValueError(f"Incomplete ORCA point-charge XYZ file: {path}")
    return [float(row[1]) for row in rows]


def make_qforce_charge_bridge(
    source_point_charges: Path,
    ext_q: Path,
    parser_charge_file: Path,
    *,
    expected_charge: float,
    tolerance: float = 1e-6,
) -> dict[str, Any]:
    charges = _read_orca_point_charge_xyz(source_point_charges)
    ext_q.parent.mkdir(parents=True, exist_ok=True)
    ext_q.write_text(
        "# CrossParGen audited external RESP charges\n"
        + "\n".join(f"{value:.12f}" for value in charges)
        + "\n",
        encoding="utf-8",
    )
    parser_charge_file.parent.mkdir(parents=True, exist_ok=True)
    parser_charge_file.write_text(
        f"{len(charges)}\n# CrossParGen RESP-to-Q-Force parser bridge\n"
        + "\n".join(
            f"{index:6d} {value: .12f}" for index, value in enumerate(charges)
        )
        + "\n",
        encoding="utf-8",
    )
    reread_ext = [
        float(line)
        for line in ext_q.read_text(encoding="utf-8").splitlines()
        if line and not line.startswith("#")
    ]
    parser_lines = parser_charge_file.read_text(encoding="utf-8").splitlines()
    reread_parser = [float(line.split()[1]) for line in parser_lines[2:]]
    checks = {
        "nonempty_charge_array": bool(charges),
        "ext_q_atom_count_exact": len(reread_ext) == len(charges),
        "parser_bridge_atom_count_exact": len(reread_parser) == len(charges),
        "ext_q_values_exact": reread_ext == charges,
        "parser_bridge_values_exact": reread_parser == charges,
        "net_charge_matches": abs(sum(charges) - expected_charge) <= tolerance,
    }
    return {
        "created_at": utc_timestamp(),
        "phase": "resp_to_qforce_external_charge_bridge",
        "source_point_charges": str(source_point_charges),
        "ext_q": str(ext_q),
        "parser_charge_file": str(parser_charge_file),
        "atom_count": len(charges),
        "charge_sum": sum(charges),
        "expected_charge": expected_charge,
        "tolerance": tolerance,
        "checks": checks,
        "accepted": all(checks.values()),
        "scope": (
            "The parser bridge satisfies Q-Force's ORCA reader, while ext_q is "
            "the authoritative nonbonded charge source used in fitting."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Bridge audited ORCA RESP charges into Q-Force external-charge files."
    )
    parser.add_argument("--source-point-charges", type=Path, required=True)
    parser.add_argument("--ext-q", type=Path, required=True)
    parser.add_argument("--parser-charge-file", type=Path, required=True)
    parser.add_argument("--expected-charge", type=float, required=True)
    parser.add_argument("--tolerance", type=float, default=1e-6)
    parser.add_argument("--out-json", type=Path, required=True)
    args = parser.parse_args()
    audit = make_qforce_charge_bridge(
        args.source_point_charges,
        args.ext_q,
        args.parser_charge_file,
        expected_charge=args.expected_charge,
        tolerance=args.tolerance,
    )
    write_json(args.out_json, audit)
    print(json.dumps({"accepted": audit["accepted"], "charge_sum": audit["charge_sum"]}))
    return 0 if audit["accepted"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
