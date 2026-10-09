from __future__ import annotations

import importlib.util
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
THICKNESS_PATH = (
    ROOT / "experiments" / "dynamic_reachable_crosslinking_v1" / "thickness_contract.py"
)
LAYERED_PATH = (
    ROOT / "experiments" / "layered_reachable_thickness_v1" / "plan_layered_reachable.py"
)


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _write_gro(path: Path, z_values: list[float], *, chlorides: list[float] | None = None) -> None:
    atoms: list[tuple[str, str, float]] = [
        ("POL", "C1", value) for value in z_values
    ]
    atoms.extend(("CL", "CL", value) for value in chlorides or [])
    lines = ["thickness fixture", str(len(atoms))]
    for index, (resname, atomname, z_nm) in enumerate(atoms, start=1):
        lines.append(
            f"{index:5d}{resname:<5}{atomname:>5}{index:5d}"
            f"{0.100:8.3f}{0.100:8.3f}{z_nm:8.3f}"
        )
    lines.append("   5.00000   5.00000  20.00000")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_material_thickness_contract_excludes_counterions_and_accepts_full_span(
    tmp_path: Path,
) -> None:
    module = _load("thickness_contract_test", THICKNESS_PATH)
    gro = tmp_path / "spread.gro"
    _write_gro(
        gro,
        [0.35 + 19.30 * index / 149 for index in range(150)],
        chlorides=[0.01, 19.99],
    )

    audit = module.audit_material_thickness(
        gro,
        minimum_robust_span_fraction=0.90,
        minimum_occupied_bin_fraction=1.0,
        maximum_interior_empty_run=0,
    )

    assert audit["accepted"] is True
    assert audit["atom_count_without_counterions"] == 150
    assert audit["occupied_bin_count"] == 15
    assert audit["maximum_interior_empty_bin_run"] == 0


def test_material_thickness_contract_rejects_collapsed_slab(tmp_path: Path) -> None:
    module = _load("thickness_contract_collapsed_test", THICKNESS_PATH)
    gro = tmp_path / "collapsed.gro"
    _write_gro(gro, [7.0 + 6.0 * index / 149 for index in range(150)])

    audit = module.audit_material_thickness(
        gro,
        minimum_robust_span_fraction=0.80,
        minimum_occupied_bin_fraction=0.85,
        maximum_interior_empty_run=1,
    )

    assert audit["accepted"] is False
    assert "robust_z_span_fraction" in audit["failures"]
    assert "occupied_z_bin_fraction" in audit["failures"]


def _edge(z_a: float, z_b: float) -> dict[str, object]:
    return {"site_a": {"z_A": z_a}, "site_b": {"z_A": z_b}}


def test_layer_contract_requires_and_accepts_adjacent_interface_coverage() -> None:
    module = _load("layered_contract_test", LAYERED_PATH)
    edges = []
    for layer in range(10):
        within_count = 10 if layer in (0, 9) else 12
        z_value = 10.0 + 20.0 * layer
        edges.extend(_edge(z_value, z_value) for _ in range(within_count))
    edges.extend(_edge(10.0, 190.0) for _ in range(3))
    edges.append(_edge(90.0, 110.0))

    assert len(edges) == 120
    assert module.layer_contract_failures(edges, 120, 200.0) == []

    without_bridges = [
        _edge(10.0 + 20.0 * (index % 10), 10.0 + 20.0 * (index % 10))
        for index in range(120)
    ]
    failures = module.layer_contract_failures(without_bridges, 120, 200.0)
    assert "z_layer_interface_bridges" in failures

