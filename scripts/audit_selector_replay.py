#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from crosspargen.audit import utc_timestamp, write_json


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit deterministic v5 selector replay")
    parser.add_argument("--primary", type=Path, required=True)
    parser.add_argument("--replay", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    primary = args.primary.resolve()
    replay = args.replay.resolve()
    primary_audit = json.loads((primary / "selector_audit.json").read_text())
    replay_audit = json.loads((replay / "selector_audit.json").read_text())
    primary_pairs = primary / "selected_pairs.csv"
    replay_pairs = replay / "selected_pairs.csv"
    primary_sha = _sha256(primary_pairs)
    replay_sha = _sha256(replay_pairs)
    success = bool(
        primary_audit.get("accepted")
        and replay_audit.get("accepted")
        and primary_audit.get("source_gro_sha256") == replay_audit.get("source_gro_sha256")
        and primary_audit.get("candidate_sha256") == replay_audit.get("candidate_sha256")
        and primary_sha == replay_sha
    )
    audit = {
        "created_at": utc_timestamp(),
        "success": success,
        "primary": str(primary),
        "replay": str(replay),
        "source_gro_sha256": primary_audit.get("source_gro_sha256"),
        "primary_candidate_sha256": primary_audit.get("candidate_sha256"),
        "replay_candidate_sha256": replay_audit.get("candidate_sha256"),
        "primary_selected_pairs_sha256": primary_sha,
        "replay_selected_pairs_sha256": replay_sha,
        "selected_pairs_byte_identical": primary_sha == replay_sha,
    }
    write_json(args.output.resolve(), audit)
    print(json.dumps(audit, indent=2))
    if not success:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
