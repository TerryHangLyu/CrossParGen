from __future__ import annotations

from pathlib import Path

from crosspargen import membrane_builder
from crosspargen.selector_runtime import (
    PINNED_V5_SHA256,
    require_selector_runtime,
    validate_selector_runtime,
)
from crosspargen.v5_balanced_selector import _load_pinned_v5


def test_selector_runtime_is_bundled_and_hash_pinned() -> None:
    selector = require_selector_runtime()
    audit = validate_selector_runtime()

    assert audit["accepted"] is True
    assert audit["actual_sha256"] == PINNED_V5_SHA256
    assert selector.parent.name == "crosspargen"
    assert "Algorithms_for_building_2D_membrane" not in str(selector)


def test_bundled_selector_exposes_required_candidate_api() -> None:
    module = _load_pinned_v5(require_selector_runtime())

    assert callable(module.build_candidate_pairs)
    assert callable(module.infer_membrane_z_frame)
    assert callable(module.hard_quota_chain_driven_balanced_nonoverlap_with_minsep)


def test_membrane_builder_uses_runtime_resolver() -> None:
    source = Path(membrane_builder.__file__).read_text(encoding="utf-8")

    assert "v5_path = require_selector_runtime()" in source
    assert "Algorithms_for_building_2D_membrane" not in source
