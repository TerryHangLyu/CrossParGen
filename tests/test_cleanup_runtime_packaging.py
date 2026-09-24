from __future__ import annotations

import importlib
from pathlib import Path

from crosspargen.cleanup_runtime import (
    CLEANUP_RUNTIME_DIR,
    PACKAGE_ROOT,
    REQUIRED_CLEANUP_RUNTIME_FILES,
    validate_cleanup_runtime,
)


def test_cleanup_runtime_is_bundled_inside_crosspargen_checkout() -> None:
    audit = validate_cleanup_runtime()

    assert audit["accepted"] is True
    assert audit["missing"] == []
    assert CLEANUP_RUNTIME_DIR == PACKAGE_ROOT / "pe_cc_smoke"
    assert len(REQUIRED_CLEANUP_RUNTIME_FILES) >= 15


def test_cleanup_runtime_import_chain_has_no_workspace_parent_dependency() -> None:
    runtime = str(CLEANUP_RUNTIME_DIR)
    module = importlib.import_module("crosspargen.make_dry_cleanup")
    reference = importlib.import_module("run_pushring_intermol_soft_loop")

    assert str(module.PE_SMOKE) == runtime
    assert Path(reference.__file__).resolve().is_relative_to(CLEANUP_RUNTIME_DIR)
