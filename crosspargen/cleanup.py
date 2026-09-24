from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

from .audit import read_json, write_json
from .criteria import evaluate_cleanup_summary, evaluate_final_qc


def load_cleanup_record(path: Path) -> dict[str, Any]:
    if path.suffix.lower() == ".json":
        return read_json(path)
    if path.suffix.lower() == ".csv":
        with path.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        if not rows:
            return {"rows": [], "accepted": False}
        if len(rows) == 1:
            return rows[0]
        return {"rows": rows}
    raise ValueError(f"unsupported cleanup summary extension: {path}")


def evaluate_cleanup_file(path: Path, out_json: Path, fmax_limit: float = 500.0) -> dict[str, Any]:
    record = load_cleanup_record(path)
    source_mode = "raw"
    if isinstance(record.get("summary"), dict):
        source_mode = "wrapper_summary"
        record = record["summary"]
        if isinstance(record.get("row"), dict):
            source_mode = "wrapper_summary_row"
            record = record["row"]
    if "rows" in record and isinstance(record["rows"], list):
        failures = []
        for index, row in enumerate(record["rows"]):
            passed, detail = evaluate_final_qc(row, fmax_limit=fmax_limit)
            if not passed:
                failures.append({"index": index, "detail": detail})
        audit = {
            "source": str(path),
            "mode": f"{source_mode}:multirow_cleanup_csv",
            "row_count": len(record["rows"]),
            "failure_count": len(failures),
            "failures": failures[:20],
            "passed": bool(record["rows"]) and not failures,
        }
    else:
        passed, detail = evaluate_cleanup_summary(record, fmax_limit=fmax_limit)
        audit = {
            "source": str(path),
            "mode": f"{source_mode}:single_cleanup_record",
            "passed": passed,
            "detail": detail,
        }
    write_json(out_json, audit)
    return audit
