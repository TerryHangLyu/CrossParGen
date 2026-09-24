from __future__ import annotations

from typing import Any


STRICT_FINAL_QC = {
    "accepted": True,
    "lbfgs_ok": True,
    "missing_params": 0,
    "bond_fail_count": 0,
    "piercing_count": 0,
    "fmax_lt": 500.0,
}


def _boolish(value: Any) -> bool | None:
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        lowered = value.strip().lower()
        if lowered in {"true", "yes", "1"}:
            return True
        if lowered in {"false", "no", "0"}:
            return False
    return None


def _intish(value: Any) -> int | None:
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def _floatish(value: Any) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def evaluate_final_qc(row: dict[str, Any], fmax_limit: float = 500.0) -> tuple[bool, dict[str, Any]]:
    values = {
        "accepted": _boolish(row.get("accepted")),
        "lbfgs_ok": _boolish(row.get("lbfgs_ok")),
        "fmax": _floatish(row.get("fmax") if "fmax" in row else row.get("Fmax")),
        "missing_params": _intish(row.get("missing_params")),
        "bond_fail_count": _intish(row.get("bond_fail_count")),
        "piercing_count": _intish(row.get("piercing_count")),
    }
    checks = {
        "accepted": values["accepted"] is True,
        "lbfgs_ok": values["lbfgs_ok"] is True,
        "fmax_lt_limit": values["fmax"] is not None and values["fmax"] < fmax_limit,
        "missing_params_zero": values["missing_params"] == 0,
        "bond_fail_count_zero": values["bond_fail_count"] == 0,
        "piercing_count_zero": values["piercing_count"] == 0,
    }
    return all(checks.values()), {"values": values, "checks": checks, "fmax_limit": fmax_limit}


def evaluate_cleanup_summary(summary: dict[str, Any], fmax_limit: float = 500.0) -> tuple[bool, dict[str, Any]]:
    """Evaluate either a flat CSV-like row or a nested cleanup summary JSON."""
    if "row" in summary and isinstance(summary["row"], dict):
        return evaluate_final_qc(summary["row"], fmax_limit=fmax_limit)

    if "final_em" not in summary and "final_qc" not in summary:
        return evaluate_final_qc(summary, fmax_limit=fmax_limit)

    final_em = summary.get("final_em") or {}
    final_qc = summary.get("final_qc") or {}
    bond = final_qc.get("bond") or {}
    detect = final_qc.get("detect") or {}
    normalized = {
        "accepted": summary.get("accepted"),
        "lbfgs_ok": final_em.get("lbfgs_ok"),
        "fmax": final_em.get("maximum_force", final_em.get("fmax")),
        "missing_params": bond.get("missing_param_count"),
        "bond_fail_count": bond.get("fail_count"),
        "piercing_count": detect.get("piercing_count"),
    }
    passed, detail = evaluate_final_qc(normalized, fmax_limit=fmax_limit)
    detail["source_shape"] = "nested_cleanup_summary"
    return passed, detail
