from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[1]
EXPERIMENT = ROOT / "experiments" / "dynamic_reachable_crosslinking_v1"


def load_script(name: str):
    sys.path.insert(0, str(EXPERIMENT))
    try:
        spec = importlib.util.spec_from_file_location(name, EXPERIMENT / f"{name}.py")
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    finally:
        sys.path.remove(str(EXPERIMENT))


def test_staged_batch_uses_source_gro_box_height(tmp_path: Path) -> None:
    module = load_script("run_staged_batch")
    gro = tmp_path / "source.gro"
    gro.write_text("test\n0\n  6.00000  7.00000  17.50000\n", encoding="utf-8")

    assert module.gro_box_height_nm(gro) == pytest.approx(17.5)


def test_targeted_precontact_parses_explicit_endpoints_and_direction() -> None:
    module = load_script("run_targeted_precontact")
    assert module.parse_endpoint_pair("2:17-9:149") == ((2, 17), (9, 149))
    with pytest.raises(ValueError, match="endpoint"):
        module.parse_endpoint_pair("2-9")

    row = module.selected_row(
        {"chain_index": 2, "sequence_index": 17},
        {"chain_index": 9, "sequence_index": 149},
        np.array([3.0, 4.0, 0.0]),
        5.0,
    )
    assert row["pull_direction"] == pytest.approx([0.6, 0.8, 0.0])


def test_all_distance_guide_cannot_materialize_unreachable_edge(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    module = load_script("plan_final_extensible")
    source = tmp_path / "source.gro"
    source.write_text("source\n", encoding="utf-8")
    config = tmp_path / "selector.json"
    config.write_text("{}\n", encoding="utf-8")
    prior = tmp_path / "prior.json"
    prior.write_text('{"selected_edges": []}\n', encoding="utf-8")
    guide = tmp_path / "guide.json"
    guide.write_text(
        json.dumps(
            {
                "stage_additions": [
                    {
                        "site_a": {"chain_index": 0, "sequence_index": 0},
                        "site_b": {"chain_index": 1, "sequence_index": 0},
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    sites = [
        {
            "chain_index": 0,
            "sequence_index": 0,
            "x_A": 0.0,
            "y_A": 0.0,
            "z_A": 0.0,
        },
        {
            "chain_index": 1,
            "sequence_index": 0,
            "x_A": 30.0,
            "y_A": 0.0,
            "z_A": 0.0,
        },
    ]
    monkeypatch.setattr(module.planner, "site_definition", lambda _path: object())
    monkeypatch.setattr(
        module,
        "build_site_inventory",
        lambda *_args, **_kwargs: (sites, [], [100.0, 100.0, 20.0]),
    )
    monkeypatch.setattr(module, "stage_contract_failures", lambda *_args: [])
    monkeypatch.setattr(module.planner, "topology_metrics", lambda _edges: {})

    output = tmp_path / "materialized.json"
    with pytest.raises(SystemExit) as exc:
        module.materialize(source, config, prior, guide, 40, output)

    assert exc.value.code == 2
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert payload["accepted"] is False
    assert payload["failures"] == ["reachable_distance"]
    assert payload["selected_edges"][0]["distance_A"] == pytest.approx(30.0)
    assert payload["selected_edges"][0]["coordinates_refreshed_from_current_source"]
