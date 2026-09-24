from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from crosspargen.membrane_builder import _rtp_canonical_projected_rows


def _write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _base_package(tmp_path: Path) -> Path:
    (tmp_path / "normalized_chemical_input.json").write_text(
        json.dumps({"force_field_backend": "ligpargen-full"}),
        encoding="utf-8",
    )
    _write_csv(
        tmp_path / "cu_state_projected_atom_types.csv",
        [
            {
                "target_state": "CU2_BRANCH",
                "rtp_atom_name": "N21",
                "element": "N",
                "atom_type": "xpoly_clp_pyn",
            },
            {
                "target_state": "CU2_BRANCH",
                "rtp_atom_name": "C21",
                "element": "C",
                "atom_type": "opls_145",
            },
        ],
    )
    return tmp_path


def test_membrane_projection_uses_final_rtp_atom_namespace(tmp_path: Path) -> None:
    package = _base_package(tmp_path)
    _write_csv(
        package / "ligpargen_full/crosslinked_atom_projection.csv",
        [
            {
                "state": "CU2_BRANCH",
                "context_local_atom_name": "N21",
                "rtp_atom_name": "N12",
            },
            {
                "state": "CU2_BRANCH",
                "context_local_atom_name": "C21",
                "rtp_atom_name": "C16",
            },
        ],
    )

    rows = _rtp_canonical_projected_rows(package)

    assert [row["rtp_atom_name"] for row in rows] == ["N12", "C16"]


def test_membrane_projection_rejects_conflicting_canonical_names(
    tmp_path: Path,
) -> None:
    package = _base_package(tmp_path)
    _write_csv(
        package / "ligpargen_full/crosslinked_atom_projection.csv",
        [
            {
                "state": "CU2_BRANCH",
                "context_local_atom_name": "N21",
                "rtp_atom_name": "N12",
            },
            {
                "state": "CU2_BRANCH",
                "context_local_atom_name": "N21",
                "rtp_atom_name": "N99",
            },
        ],
    )

    with pytest.raises(ValueError, match="Conflicting canonical atom names"):
        _rtp_canonical_projected_rows(package)


def test_membrane_projection_preserves_legacy_names_without_overlay(
    tmp_path: Path,
) -> None:
    package = _base_package(tmp_path)

    rows = _rtp_canonical_projected_rows(package)

    assert [row["rtp_atom_name"] for row in rows] == ["N21", "C21"]
