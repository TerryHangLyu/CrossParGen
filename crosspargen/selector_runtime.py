from __future__ import annotations

import hashlib
from pathlib import Path


PINNED_V5_SHA256 = "9b3dd7bf61263be7a935c9c1d9f19f5fe15b9a78b9c5f3d20216ec7cd697a7a4"
PINNED_V5_SELECTOR = Path(__file__).with_name("pinned_v5_selector.py")


def validate_selector_runtime() -> dict[str, object]:
    exists = PINNED_V5_SELECTOR.is_file()
    actual_sha256 = (
        hashlib.sha256(PINNED_V5_SELECTOR.read_bytes()).hexdigest() if exists else None
    )
    return {
        "accepted": bool(exists and actual_sha256 == PINNED_V5_SHA256),
        "selector_path": str(PINNED_V5_SELECTOR),
        "expected_sha256": PINNED_V5_SHA256,
        "actual_sha256": actual_sha256,
        "missing": [] if exists else [PINNED_V5_SELECTOR.name],
    }


def require_selector_runtime() -> Path:
    audit = validate_selector_runtime()
    if not audit["accepted"]:
        if audit["missing"]:
            detail = "missing " + ", ".join(str(item) for item in audit["missing"])
        else:
            detail = (
                f"SHA256 mismatch: expected {audit['expected_sha256']}, "
                f"found {audit['actual_sha256']}"
            )
        raise RuntimeError(f"CrossParGen selector runtime is invalid: {detail}")
    return PINNED_V5_SELECTOR
