from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace


ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "pe_cc_smoke" / "experimental_squeeze_guided_bonds.py"


def _load_cleanup_loop(monkeypatch):
    script_dir = ROOT / "pe_cc_smoke"
    monkeypatch.syspath_prepend(str(script_dir))
    spec = importlib.util.spec_from_file_location(
        "run_pushring_intermol_soft_loop_for_test",
        script_dir / "run_pushring_intermol_soft_loop.py",
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_unbonded_fallback_is_sent_only_to_ring_anchor_recovery(
    tmp_path: Path,
    monkeypatch,
) -> None:
    module = _load_cleanup_loop(monkeypatch)
    commands: list[list[str]] = []

    def fake_run_logged(command, workdir, log_name):
        commands.append(command)
        summary = command[command.index("--summary") + 1]
        (Path(workdir) / summary).write_text("{}\n", encoding="utf-8")

    monkeypatch.setattr(module, "run_logged", fake_run_logged)
    args = SimpleNamespace(
        guided_piercing_move_mode="same-residue",
        guided_piercing_clearance_a=2.0,
        guided_piercing_max_step_a=4.0,
        guided_piercing_max_events=20,
    )

    module.guided_piercing_recovery(tmp_path, "input.gro", "guide.tsv", "guided", args)
    module.ring_anchor_outside_recovery(tmp_path, "input.gro", "guide.tsv", "anchor", args)

    assert "--unbonded-fallback" not in commands[0]
    assert "experimental_separate_guided_piercing.py" in commands[0][1]
    assert "--unbonded-fallback" in commands[1]
    assert "experimental_place_ring_anchor_outside.py" in commands[1][1]


def test_small_soft_piercing_with_bond_failures_uses_ring_anchor_recovery(
    tmp_path: Path,
    monkeypatch,
) -> None:
    module = _load_cleanup_loop(monkeypatch)
    calls: list[tuple[str, str]] = []

    def fake_anchor(workdir, gro, guide_tsv, prefix, args):
        calls.append(("anchor", guide_tsv))
        return "anchored.gro", {"applied_count": 13}

    def fake_post_anchor(workdir, gro, prefix, args):
        calls.append(("post_anchor", gro))
        return "recovered.gro", {"accepted_geometry": True}

    monkeypatch.setattr(module, "ring_anchor_outside_recovery", fake_anchor)
    monkeypatch.setattr(module, "post_anchor_bond_recovery", fake_post_anchor)
    args = SimpleNamespace(
        soft_guided_recovery=True,
        soft_guided_piercing_threshold=15,
        soft_guided_bond_threshold=3,
    )
    qc = {
        "detect": {"piercing_count": 13, "report": "residual.tsv"},
        "bond": {"fail_count": 6},
    }

    gro, action = module.choose_soft_guided_recovery(
        tmp_path,
        "soft_qc",
        "soft.gro",
        qc,
        args,
    )

    assert gro == "recovered.gro"
    assert action["kind"] == "soft_ring_anchor_outside"
    assert calls == [("anchor", "residual.tsv"), ("post_anchor", "anchored.gro")]


def test_short_terminal_bond_is_lengthened_without_moving_heavy_atom(tmp_path: Path) -> None:
    (tmp_path / "input.gro").write_text(
        "short terminal bond\n"
        "3\n"
        "    1MOL     C1    1   1.000   1.000   1.000\n"
        "    1MOL     H1    2   1.061   1.000   1.000\n"
        "    1MOL     C2    3   0.850   1.000   1.000\n"
        "   3.00000   3.00000   3.00000\n",
        encoding="utf-8",
    )
    (tmp_path / "topol.top").write_text(
        "[ atoms ]\n"
        "1 CT 1 MOL C1 1 0.0 12.011\n"
        "2 HC 1 MOL H1 1 0.0 1.008\n"
        "3 CT 1 MOL C2 1 0.0 12.011\n"
        "\n[ bonds ]\n"
        "1 2 1\n"
        "1 3 1\n",
        encoding="utf-8",
    )
    with (tmp_path / "guide.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=("atom_i", "atom_j", "b0_a", "delta_a", "abs_delta_a"),
        )
        writer.writeheader()
        writer.writerow(
            {
                "atom_i": 1,
                "atom_j": 2,
                "b0_a": 1.09,
                "delta_a": -0.48,
                "abs_delta_a": 0.48,
            }
        )

    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--workdir",
            str(tmp_path),
            "--gro",
            "input.gro",
            "--top",
            "topol.top",
            "--guide-csv",
            "guide.csv",
            "--out",
            "out.gro",
            "--summary",
            "summary.json",
            "--repair-short-bonds",
            "--target-extra-a",
            "0.0",
            "--max-step-a",
            "0.2",
            "--cycles",
            "4",
        ],
        check=True,
        text=True,
        capture_output=True,
    )

    lines = (tmp_path / "out.gro").read_text(encoding="utf-8").splitlines()
    carbon_x = float(lines[2][20:28])
    hydrogen_x = float(lines[3][20:28])
    assert carbon_x == 1.0
    assert abs((hydrogen_x - carbon_x) * 10.0 - 1.09) < 0.011
    audit = json.loads((tmp_path / "summary.json").read_text(encoding="utf-8"))
    assert audit["repair_short_bonds"] is True
    assert {event.get("mode") for event in audit["events"] if event.get("applied")} == {
        "terminal_atom_only"
    }
