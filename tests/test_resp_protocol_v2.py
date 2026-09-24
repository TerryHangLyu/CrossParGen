from __future__ import annotations

import json
from pathlib import Path

from crosspargen.copolymer_input import write_copolymer_input_package
from crosspargen.cu_state_resp import _run_one


def test_cu_state_resp_uses_dedicated_terminals_and_gas_phase_b3lyp(
    tmp_path: Path,
) -> None:
    package = tmp_path / "package"
    write_copolymer_input_package(
        package,
        name="RESP_V2",
        cru=[
            "[*]C(c1cc[n+](CCCCCS(=O)(=O)[O-])cc1)C[*]",
            "[*]C(c1ccncc1)C[*]",
            "[*]C(c1ccncc1)C[*]",
            "[*]C(c1ccncc1)C[*]",
            "[*]C(c1ccccc1)C[*]",
        ],
        branching_residue="[*:1]C(c1cc[n+]([*:3])cc1)C[*:2]",
        branching_index=[1, 2, 3],
        crosslinker="[*:1]CC(O)OCCOCCOC(O)C[*:2]",
        cu_charge=[0, 0, 0, 0, 0],
        starting_cap="H",
        ending_cap="H",
        resp_cap=["[C[*]]"] * 5,
        crosslinker_charge=2,
    )

    plan = json.loads((package / "cu_state_resp_model_plan.json").read_text())
    assert plan["terminal_model_policy"] == "dedicated_start_normal_end_models"
    assert plan["resp_protocol"]["functional"] == "B3LYP"
    assert plan["resp_protocol"]["phase"] == "gas"
    assert plan["model_count"] == 6

    by_state = {model["state_type"]: model for model in plan["models"]}
    assert by_state["starting"]["target_state"] == "CU0_START"
    assert by_state["ending"]["target_state"] == "CU4_END"
    assert by_state["starting"]["orca_protocol"]["formal_negative_center_present"]
    assert by_state["starting"]["orca_protocol"]["opt_freq"]["basis"] == "6-31+G(d,p)"
    assert by_state["ending"]["orca_protocol"]["opt_freq"]["basis"] == "6-31G(d,p)"

    for model in plan["models"]:
        protocol = model["orca_protocol"]
        assert protocol["functional"] == "B3LYP"
        assert protocol["phase"] == "gas"
        assert protocol["solvent_model"] is None
        assert protocol["resp"]["basis"] == "6-311++G(d,p)"
        opt_text = Path(protocol["opt_freq"]["input"]).read_text()
        resp_text = Path(protocol["resp"]["input"]).read_text()
        assert " SMD" not in opt_text + resp_text
        assert " CPCM" not in opt_text + resp_text
        opt_route = next(line for line in opt_text.splitlines() if line.startswith("!"))
        assert " RESP " not in f" {opt_route} "
        assert "! B3LYP 6-311++G(d,p) RESP TightSCF" in resp_text


def test_terminal_models_retain_real_h_caps_but_exclude_methyl_resp_caps(
    tmp_path: Path,
) -> None:
    package = tmp_path / "package"
    write_copolymer_input_package(
        package,
        name="PE_RESP_V2",
        cru=["[*]CC[*]"] * 5,
        branching_residue="[*:1]C([*:3])C[*:2]",
        branching_index=[1, 2],
        crosslinker="[*:1]CC[*:2]",
        cu_charge=[0] * 5,
        starting_cap="H",
        ending_cap="H",
        resp_cap=["[C[*]]"] * 5,
        crosslinker_charge=0,
    )
    plan = json.loads((package / "cu_state_resp_model_plan.json").read_text())
    start = next(model for model in plan["models"] if model["state_type"] == "starting")
    normal = next(model for model in plan["models"] if model["state_type"] == "ordinary")
    end = next(model for model in plan["models"] if model["state_type"] == "ending")

    assert start["resp_cap_atom_count"] < normal["resp_cap_atom_count"]
    assert end["resp_cap_atom_count"] < normal["resp_cap_atom_count"]
    assert start["retained_atom_count"] > 0
    assert end["retained_atom_count"] > 0


def test_two_stage_runner_gates_resp_on_successful_opt_freq(
    tmp_path: Path, monkeypatch
) -> None:
    model_id = "m0"
    opt_input = tmp_path / "m0_optfreq.inp"
    resp_input = tmp_path / "m0_resp.inp"
    opt_output = tmp_path / "m0_optfreq.out"
    resp_output = tmp_path / "m0_resp.out"
    optimized = tmp_path / "m0_optfreq.xyz"
    opt_input.write_text("! B3LYP 6-31G(d,p) Opt Freq\n")
    resp_input.write_text("! B3LYP 6-311++G(d,p) RESP\n")
    spec = {
        "orca_protocol": {
            "version": "xpoly_resp_gas_b3lyp_v2",
            "opt_freq": {
                "input": str(opt_input),
                "output": str(opt_output),
                "optimized_geometry": str(optimized),
            },
            "resp": {"input": str(resp_input), "output": str(resp_output)},
        }
    }
    calls: list[str] = []

    def fake_run(_orca: Path, inp: Path, output: Path, _model_dir: Path):
        calls.append(inp.name)
        if inp == opt_input:
            output.write_text(
                "THE OPTIMIZATION HAS CONVERGED\n"
                "VIBRATIONAL FREQUENCIES\n"
                "  6:  15.00 cm**-1\n"
                "ORCA TERMINATED NORMALLY\n"
            )
            optimized.write_text("1\noptimized\nH 0 0 0\n")
        else:
            output.write_text("RESP CHARGES\nORCA TERMINATED NORMALLY\n")
        return {"elapsed_seconds": 0.1, "output": str(output)}

    monkeypatch.setattr("crosspargen.cu_state_resp._run_orca_input", fake_run)
    result = _run_one(tmp_path, model_id, Path("/fake/orca"), spec)

    assert calls == ["m0_optfreq.inp", "m0_resp.inp"]
    assert result["terminated_normally"] is True
    assert result["frequency_summary"]["accepted"] is True
    assert result["resp_table_present"] is True
