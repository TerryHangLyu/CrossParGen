from __future__ import annotations

import csv
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from crosspargen import dry_membrane_uniformity_qc as qc


ROOT = Path(__file__).resolve().parents[1]


def _write_gro(path: Path) -> None:
    atoms = [
        (1, "POL", "C1", 0.10, 0.10, 0.40),
        (2, "POL", "C2", 0.90, 0.10, 0.50),
        (3, "POL", "C3", 0.10, 0.90, 0.60),
        (4, "POL", "C4", 0.90, 0.90, 0.70),
        (5, "XLK", "X1", 0.50, 0.50, 0.55),
        (5, "XLK", "X2", 0.52, 0.50, 0.57),
        (6, "CL", "CL", 0.30, 0.30, 0.50),
    ]
    lines = ["portable uniformity fixture", str(len(atoms))]
    for atom_id, (resid, resname, atomname, x, y, z) in enumerate(atoms, start=1):
        lines.append(
            f"{resid:5d}{resname:<5}{atomname:>5}{atom_id:5d}"
            f"{x:8.3f}{y:8.3f}{z:8.3f}"
        )
    lines.append("1.00000 1.00000 1.00000")
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def _write_summary(path: Path) -> None:
    rows = [
        ("chain_pair", 1),
        ("chain_pair", 0),
        ("chain_partner_degree", 1),
        ("chain_sequence_bin", 1),
        ("chain_segments", 2),
    ]
    with path.open("w", encoding="ascii", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["metric", "count"])
        writer.writerows(rows)


def test_generalized_script_runs_without_sibling_reference(tmp_path: Path) -> None:
    gro = tmp_path / "membrane.gro"
    summary = tmp_path / "xlink_balance_summary.csv"
    scores = tmp_path / "scores.tsv"
    audit = tmp_path / "uniformity_audit.json"
    _write_gro(gro)
    _write_summary(summary)
    isolated_cwd = tmp_path / "isolated" / "run"
    isolated_cwd.mkdir(parents=True)

    completed = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "generalized_dry_membrane_qc.py"),
            "--gro",
            str(gro),
            "--label",
            "isolated",
            "--out",
            str(scores),
            "--xlink-summary",
            str(summary),
            "--audit",
            str(audit),
            "--overwrite",
        ],
        cwd=isolated_cwd,
        env={key: value for key, value in os.environ.items() if "ALGORITHMS_FOR" not in key.upper()},
        text=True,
        capture_output=True,
        check=False,
    )

    assert completed.returncode == 0, completed.stdout + completed.stderr
    rows = list(csv.DictReader(scores.open(encoding="utf-8"), delimiter="\t"))
    assert len(rows) == 1
    assert all(
        math.isfinite(float(value))
        for key, value in rows[0].items()
        if key not in {"label", "crosslinker_resname"}
    )
    provenance = json.loads(audit.read_text(encoding="utf-8"))
    source = Path(provenance["implementation_source"])
    assert provenance["accepted"] is True
    assert provenance["returncode"] == 0
    assert source.parent.name == "crosspargen"
    assert "Algorithms_for_building_2D_membrane" not in source.as_posix()


def test_uniformity_provenance_rejects_changed_inputs_code_or_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    gro = tmp_path / "membrane.gro"
    summary = tmp_path / "summary.csv"
    output = tmp_path / "scores.tsv"
    audit = tmp_path / "audit.json"
    _write_gro(gro)
    _write_summary(summary)
    qc.run_uniformity_qc(
        gro,
        label="candidate",
        output=output,
        xlink_summary=summary,
        audit_path=audit,
        append=False,
    )
    kwargs = {
        "gro": gro,
        "output": output,
        "xlink_summary": summary,
        "crosslinker_resname": "XLK",
        "num_chains": 10,
    }
    assert qc.validate_uniformity_qc_provenance(audit, **kwargs)["accepted"]

    original_gro = gro.read_text(encoding="ascii")
    gro.write_text(original_gro.replace("0.400", "0.401", 1), encoding="ascii")
    assert "input_gro_sha256" in qc.validate_uniformity_qc_provenance(
        audit, **kwargs
    )["failures"]
    gro.write_text(original_gro, encoding="ascii")

    original_summary = summary.read_text(encoding="ascii")
    summary.write_text(original_summary + "chain_pair,2\n", encoding="ascii")
    assert "xlink_summary_sha256" in qc.validate_uniformity_qc_provenance(
        audit, **kwargs
    )["failures"]
    summary.write_text(original_summary, encoding="ascii")

    output.write_text(output.read_text(encoding="utf-8") + "corrupt\n", encoding="utf-8")
    assert "output_tsv_sha256" in qc.validate_uniformity_qc_provenance(
        audit, **kwargs
    )["failures"]

    payload = json.loads(audit.read_text(encoding="utf-8"))
    payload["implementation_source_sha256"] = "older-implementation"
    audit.write_text(json.dumps(payload), encoding="utf-8")
    assert "implementation_source_sha256" in qc.validate_uniformity_qc_provenance(
        audit, **kwargs
    )["failures"]


def test_runtime_self_test_uses_package_internal_implementation() -> None:
    result = qc.runtime_self_test()
    assert result["accepted"] is True
    assert result["implementation_inside_crosspargen_package"] is True
    assert "Algorithms_for_building_2D_membrane" not in result[
        "implementation_source"
    ]


def test_uniformity_module_runs_from_isolated_package_copy(tmp_path: Path) -> None:
    target = tmp_path / "isolated_site"
    isolated_package = target / "crosspargen"
    isolated_package.mkdir(parents=True)
    for name in ("__init__.py", "audit.py", "dry_membrane_uniformity_qc.py", "topology_uniformity.py"):
        shutil.copy2(ROOT / "crosspargen" / name, isolated_package / name)
    gro = tmp_path / "isolated.gro"
    scores = tmp_path / "isolated.tsv"
    audit = tmp_path / "isolated.json"
    _write_gro(gro)
    env = os.environ.copy()
    env["PYTHONPATH"] = str(target)
    completed = subprocess.run(
        [
            sys.executable,
            "-m",
            "crosspargen.dry_membrane_uniformity_qc",
            "--gro",
            str(gro),
            "--label",
            "isolated-copy",
            "--out",
            str(scores),
            "--audit",
            str(audit),
            "--overwrite",
        ],
        cwd=tmp_path,
        env=env,
        text=True,
        capture_output=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    provenance = json.loads(audit.read_text(encoding="utf-8"))
    assert Path(provenance["implementation_source"]).is_relative_to(target)
    assert provenance["implementation_inside_crosspargen_package"] is True


def test_periodic_grid_metrics_are_invariant_to_global_xy_translation() -> None:
    rng = np.random.default_rng(20260929)
    box = np.asarray([8.2, 7.4], dtype=float)
    points = rng.random((240, 2)) * box
    translated = np.mod(points + np.asarray([2.137, -1.913]), box)

    original_cv = qc.phase_averaged_grid_cv(
        points, box, (5, 5), periodic_axes=(0, 1)
    )
    translated_cv = qc.phase_averaged_grid_cv(
        translated, box, (5, 5), periodic_axes=(0, 1)
    )
    original_occupancy = qc.phase_averaged_grid_occupancy(
        points, box, (5, 5), periodic_axes=(0, 1)
    )
    translated_occupancy = qc.phase_averaged_grid_occupancy(
        translated, box, (5, 5), periodic_axes=(0, 1)
    )

    np.testing.assert_allclose(translated_cv, original_cv, rtol=0.0, atol=1.0e-12)
    np.testing.assert_allclose(
        translated_occupancy, original_occupancy, rtol=0.0, atol=1.0e-12
    )


def test_chain_metrics_ignore_crosslinker_residues() -> None:
    atoms: list[dict[str, str]] = []
    coordinates: list[list[float]] = []
    for chain in range(4):
        for residue in range(5):
            atoms.append(
                {
                    "resid": str(chain * 5 + residue + 1),
                    "resname": "POL",
                    "atomname": "C",
                }
            )
            coordinates.append(
                [
                    (0.3 + 1.2 * chain + 0.12 * residue) % 5.0,
                    (0.4 + 0.8 * chain + 0.07 * residue) % 5.0,
                    0.5 + 0.02 * residue,
                ]
            )
    box = np.asarray([5.0, 5.0, 2.0], dtype=float)
    baseline = qc.chain_metrics(
        atoms, np.asarray(coordinates), box, 4, crosslinker_resname="XLK"
    )

    augmented_atoms = list(atoms)
    augmented_coordinates = list(coordinates)
    for index in range(12):
        augmented_atoms.append(
            {"resid": str(100 + index), "resname": "XLK", "atomname": "X"}
        )
        augmented_coordinates.append(
            [4.8 - 0.1 * (index % 3), 0.1 * (index % 4), 1.0]
        )
    augmented = qc.chain_metrics(
        augmented_atoms,
        np.asarray(augmented_coordinates),
        box,
        4,
        crosslinker_resname="XLK",
    )

    np.testing.assert_allclose(augmented, baseline, rtol=0.0, atol=1.0e-12)
