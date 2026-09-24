from __future__ import annotations

import json
from pathlib import Path

import pytest

from crosspargen import cli
from crosspargen.capabilities import (
    ArchitectureMode,
    ForceFieldBackend,
    GeometryMode,
    ReactionMode,
    capability_matrix,
    evaluate_capability,
    selection_from_input,
)
from crosspargen.copolymer_input import write_copolymer_input_package


def test_capability_enums_normalize_legacy_cli_terms() -> None:
    selection = selection_from_input(
        architecture="legacy_single_cru",
        polymer_mode="ordinary_polymer",
        backend="gromacs-oplsaa",
        chains=5,
        cus_per_chain=121,
    )

    assert selection.architecture is ArchitectureMode.SINGLE_CRU
    assert selection.reaction is ReactionMode.NON_CROSSLINKED
    assert selection.force_field is ForceFieldBackend.FOYER_GROMACS_OPLSAA
    assert selection.geometry is GeometryMode.DRY_2D_MEMBRANE
    assert evaluate_capability(selection).accepted is True


def test_ligpargen_full_crosslinked_package_is_supported(tmp_path: Path) -> None:
    summary = write_copolymer_input_package(
        tmp_path,
        name="PE_XLINK",
        cru=["[*]CC[*]"],
        branching_residue="[*:1]C([*:3])C[*:2]",
        branching_index=[0],
        crosslinker="[*]CC[*]",
        cu_charge=[0],
        force_field_backend="ligpargen-full",
    )

    audit = json.loads((tmp_path / "capability_contract.json").read_text())
    assert summary["passed"] is True
    assert audit["accepted"] is True
    assert audit["support_level"] == "validated"


def test_capability_matrix_is_complete() -> None:
    rows = capability_matrix()
    assert len(rows) == 48
    assert sum(bool(row["accepted"]) for row in rows) == 36


def test_periodic_bulk_is_an_explicit_geometry_mode() -> None:
    selection = selection_from_input(
        architecture="single_cru",
        polymer_mode="crosslinked_polymer",
        backend="ligpargen-full",
        chains=10,
        cus_per_chain=150,
        geometry="bulk3d",
    )
    assert selection.geometry is GeometryMode.PERIODIC_3D_BULK
    assert evaluate_capability(selection).accepted is True


def test_copolymer_input_records_periodic_bulk_box(tmp_path: Path) -> None:
    summary = write_copolymer_input_package(
        tmp_path,
        name="PE_BULK",
        cru=["[*]CC[*]"],
        branching_residue="[*:1]C([*:3])C[*:2]",
        branching_index=[0],
        crosslinker="[*]CC[*]",
        cu_charge=[0],
        chains=4,
        cus_per_chain=20,
        crosslinks=4,
        geometry_mode="bulk3d",
        box_nm=(8.0, 9.0, 10.0),
    )
    normalized = json.loads(
        (tmp_path / "normalized_chemical_input.json").read_text()
    )
    target = json.loads((tmp_path / "target_system.json").read_text())
    assert summary["passed"] is True
    assert normalized["geometry_mode"] == "periodic_3d_bulk"
    assert normalized["system_scale"]["box_nm"] == [8.0, 9.0, 10.0]
    assert target["geometry_mode"] == "periodic_3d_bulk"
    assert target["box_lengths_nm"] == [8.0, 9.0, 10.0]


def test_ligpargen_full_ordered_multiblock_is_regression_validated() -> None:
    selection = selection_from_input(
        architecture="ordered_multiblock",
        polymer_mode="ordinary_polymer",
        backend="ligpargen-full",
        chains=1,
        cus_per_chain=156,
    )
    decision = evaluate_capability(selection)
    assert decision.accepted is True
    assert decision.support_level == "validated"
    assert decision.caveats == ()


def test_boss_direct_is_explicitly_experimental_and_resp_only() -> None:
    selection = selection_from_input(
        architecture="single_cru",
        polymer_mode="ordinary_polymer",
        backend="boss-direct",
        chains=None,
        cus_per_chain=None,
    )
    decision = evaluate_capability(selection)
    assert selection.force_field is ForceFieldBackend.BOSS_DIRECT
    assert decision.accepted is True
    assert decision.support_level == "experimental"
    assert decision.caveats == (
        "boss_direct_requires_local_boss_5_1_and_explicit_xpoly_resp_before_production",
    )


def test_show_capabilities_cli_writes_versioned_json(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    output = tmp_path / "capabilities.json"
    assert cli.main(["show-capabilities", "--out", str(output)]) == 0
    payload = json.loads(output.read_text(encoding="utf-8"))
    printed = json.loads(capsys.readouterr().out)
    assert payload == printed
    assert payload["schema_version"] == 2
    assert len(payload["capabilities"]) == 48
