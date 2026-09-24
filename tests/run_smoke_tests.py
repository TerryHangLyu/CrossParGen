from __future__ import annotations

import importlib.util
import tempfile
import sys
from pathlib import Path

MAINLINE_ROOT = Path(__file__).resolve().parents[1]
if str(MAINLINE_ROOT) not in sys.path:
    sys.path.insert(0, str(MAINLINE_ROOT))

from crosspargen.evidence import audit_reference_evidence
from crosspargen.chemical_input import (
    DEFAULT_PE_CROSSLINK_FRAGMENT,
    normalize_two_port_cru,
    write_pe_aromatic_crosslink_input_package,
    write_pe_chemical_input_package,
)
from crosspargen.copolymer_input import (
    normalize_branching_residue,
    normalize_ports,
    write_copolymer_input_package,
)
from crosspargen.copolymer_build import build_copolymer_target
from crosspargen.copolymer_schema import load_copolymer_schema
from crosspargen.cli import build_parser
from crosspargen.pe_aromatic_build import CROSSLINK_COUNT, DP, plan_links
from crosspargen.pe_aromatic_cleanup import LBFGS_MDP
from crosspargen.planarity_qc import _read_topology_impropers
from crosspargen.references import ReferencePaths
from crosspargen.regression import audit_native_regressions
from crosspargen.snapshot import create_reference_snapshot
from crosspargen.workflows import write_blueprints


def main() -> int:
    project_root = Path(__file__).resolve().parents[2]
    audit = audit_reference_evidence(ReferencePaths(project_root=project_root))
    if not audit.passed:
        for item in audit.requirements:
            if not item.passed:
                print(f"FAIL {item.requirement}: {item.evidence} {item.detail}")
        return 2

    with tempfile.TemporaryDirectory() as tmp:
        reordered_improper_topology = Path(tmp) / "reordered_improper.top"
        reordered_improper_topology.write_text(
            """[ atoms ]
1 opls_145 1 TST A1 1 0.0 12.0
2 opls_145 1 TST C1 1 0.0 12.0
3 opls_145 1 TST A2 1 0.0 12.0
4 opls_140 1 TST A3 1 0.0 1.0
5 opls_467 2 TST B1 2 0.0 16.0
6 opls_471 2 TST C2 2 0.0 12.0
7 opls_466 2 TST B2 2 0.0 16.0
8 opls_145 2 TST B3 2 0.0 12.0
[ bonds ]
1 2 1
2 3 1
2 4 1
5 6 1
6 7 1
6 8 1
[ dihedrals ]
1 2 3 4 1 improper_Z_CA_X_Y
5 7 6 8 1 improper_O_C_X_Y
""",
            encoding="utf-8",
        )
        _atoms, reordered_impropers = _read_topology_impropers(
            reordered_improper_topology
        )
        if [row[2] for row in reordered_impropers] != [2, 6]:
            print(
                "FAIL graph-based improper center inference: "
                f"{reordered_impropers}"
            )
            return 2

        links = plan_links()
        if len(links) != CROSSLINK_COUNT or CROSSLINK_COUNT != 120 or DP != 150:
            print(f"FAIL PE aromatic target plan: links={len(links)} DP={DP}")
            return 2
        selected_per_chain = {chain: 0 for chain in range(10)}
        for link in links:
            if link.chain_a == link.chain_b or not 1 < link.repeat < DP:
                print(f"FAIL invalid PE aromatic link: {link}")
                return 2
            selected_per_chain[link.chain_a] += 1
            selected_per_chain[link.chain_b] += 1
        if set(selected_per_chain.values()) != {24}:
            print(f"FAIL unbalanced PE aromatic link plan: {selected_per_chain}")
            return 2
        required_lbfgs = [
            "integrator              = l-bfgs",
            "emtol                   = 100.0",
            "constraints             = none",
            "pbc                     = xyz",
            "vdwtype                 = PME",
            "lj-pme-comb-rule        = Geometric",
        ]
        if any(item not in LBFGS_MDP for item in required_lbfgs):
            print("FAIL mainline L-BFGS policy is incomplete")
            return 2
        explicit = normalize_two_port_cru("[*:1]CC[*:2]", polymer_name="PE")
        if explicit["normalized_cru"] != "[*:1]CC[*:2]":
            print(f"FAIL explicit CRU normalization: {explicit}")
            return 2
        shorthand = normalize_two_port_cru("[*]CC[*]", polymer_name="PE")
        if shorthand["normalized_cru"] != "[*:1]CC[*:2]":
            print(f"FAIL shorthand CRU normalization: {shorthand}")
            return 2
        chem = write_pe_chemical_input_package(
            Path(tmp) / "chem_input_pe",
            polymer_name="PE",
            cru="[*]CC[*]",
            crosslink_fragment=DEFAULT_PE_CROSSLINK_FRAGMENT,
        )
        if not chem["passed"]:
            print(f"FAIL chemical input package: {chem}")
            return 2
        residue_plan = Path(tmp) / "chem_input_pe" / "residue_state_plan.json"
        oligomer_validation = Path(tmp) / "chem_input_pe" / "oligomer_validation.json"
        if not residue_plan.exists() or not oligomer_validation.exists():
            print("FAIL missing chemical input planning artifacts")
            return 2
        if importlib.util.find_spec("foyer") is not None:
            typed = write_pe_chemical_input_package(
                Path(tmp) / "chem_input_pe_foyer",
                polymer_name="PE",
                cru="[*]CC[*]",
                crosslink_fragment=DEFAULT_PE_CROSSLINK_FRAGMENT,
                run_foyer=True,
            )
            if not typed["passed"]:
                print(f"FAIL Foyer chemical input package: {typed}")
                return 2
            if not (Path(tmp) / "chem_input_pe_foyer" / "residue_atom_types.csv").exists():
                print("FAIL missing Foyer residue atom types")
                return 2

        cu0 = normalize_ports(
            "[*]C(c1ccccc1)C[*]", expected_ports=2, component_id="CU0"
        )
        if cu0.normalized_smiles != "[*:1]C(c1ccccc1)C[*:2]":
            print(f"FAIL three-CU normalization: {cu0}")
            return 2
        try:
            normalize_ports(
                "[*]C(c1cccccc1)C[*]",
                expected_ports=2,
                component_id="CU0",
            )
        except ValueError as exc:
            if "RDKit could not parse" not in str(exc):
                print(f"FAIL malformed aromatic CU error is not explicit: {exc}")
                return 2
        else:
            print("FAIL malformed seven-carbon aromatic CU was accepted")
            return 2
        branch = normalize_branching_residue("[*]C[*]C[*]")
        if branch.normalized_smiles != "[*:1]C([*:2])C[*:3]":
            print(f"FAIL branching normalization: {branch}")
            return 2
        parsed_aliases = build_parser().parse_args(
            [
                "copolymer-input",
                "--name",
                "COP3",
                "--CRU",
                "[*]C(c1ccccc1)C[*]",
                "[*]CC[*]",
                "[*]C(O)C[*]",
                "--branching_residue",
                "[*]C[*]C[*]",
                "--branching_index",
                "2",
                "--crosslinker",
                "[*]OC(=O)c1ccc(cc1)C(=O)O[*]",
                "--CU_charge",
                "0",
                "0",
                "0",
                "--starting_cap",
                "H",
                "--resp_cap",
                "CH3",
                "--ending_cap",
                "H",
                "--crosslinker_charge",
                "0",
                "--out-dir",
                str(Path(tmp) / "alias_parse_only"),
            ]
        )
        if (
            parsed_aliases.branching_index != [2]
            or parsed_aliases.cu_charge != [0, 0, 0]
            or parsed_aliases.starting_cap != "H"
            or parsed_aliases.resp_cap != ["CH3"]
        ):
            print(f"FAIL underscore CLI aliases: {parsed_aliases}")
            return 2
        copolymer = write_copolymer_input_package(
            Path(tmp) / "copolymer_three_cu",
            name="COP3",
            cru=[
                "[*]C(c1ccccc1)C[*]",
                "[*]CC[*]",
                "[*]C(O)C[*]",
            ],
            branching_residue="[*]C[*]C[*]",
            branching_index=2,
            crosslinker="[*]OC(=O)c1ccc(cc1)C(=O)O[*]",
            cu_charge=[0, 0, 0],
            run_foyer=importlib.util.find_spec("foyer") is not None,
        )
        if not copolymer["passed"]:
            print(f"FAIL three-CU copolymer input package: {copolymer}")
            return 2
        if copolymer["residue_state_count"] != 5:
            print(
                "FAIL whole-CRU residue-state inference: "
                f"{copolymer['residue_state_count']}"
            )
            return 2
        if (
            copolymer["crosslinked_model"]["residue_instance_count"]
            != 7
            or copolymer["crosslinked_model"]["component_instance_count"] != 19
        ):
            print(
                "FAIL three-CRU-per-chain crosslinked context: "
                f"{copolymer['crosslinked_model']}"
            )
            return 2
        if (
            copolymer["ordinary_model"]["residue_instance_count"] != 3
            or copolymer["ordinary_model"]["component_instance_count"] != 9
        ):
            print(f"FAIL whole-CRU ordinary context: {copolymer['ordinary_model']}")
            return 2
        resp_plan = copolymer["resp_model_plan"]
        expected_resp_formulas = {
            "cru_start_resp": "C13H20O",
            "cru_normal_resp": "C14H22O",
            "cru_end_resp": "C13H20O",
            "cru_branch_crosslink_resp": "C36H46O4",
        }
        observed_resp_formulas = {
            model["model"]: model["formula"] for model in resp_plan["models"]
        }
        if (
            resp_plan["model_count"] != 4
            or not resp_plan["accepted"]
            or observed_resp_formulas != expected_resp_formulas
        ):
            print(f"FAIL whole-CRU RESP models: {resp_plan}")
            return 2
        for name in [
            "normalized_chemical_input.json",
            "residue_state_plan.json",
            "ordinary_typing_model.mol2",
            "crosslinked_typing_model.mol2",
            "parameter_readiness_audit.json",
            "resp_model_plan.json",
            "resp_equivalent_atoms.json",
            "resp_charge_constraints.json",
            "copolymer_input_package_summary.json",
        ]:
            if not (Path(tmp) / "copolymer_three_cu" / name).exists():
                print(f"FAIL missing three-CU artifact {name}")
                return 2
        for model_id in expected_resp_formulas:
            for suffix in [
                ".mol2",
                "_initial.xyz",
                "_optfreq.inp",
                "_resp.inp",
                "_graph.json",
                "_atom_provenance.csv",
            ]:
                if not (
                    Path(tmp)
                    / "copolymer_three_cu"
                    / "resp_models"
                    / f"{model_id}{suffix}"
                ).exists():
                    print(f"FAIL missing whole-CRU RESP artifact {model_id}{suffix}")
                    return 2
            inp_text = (
                Path(tmp)
                / "copolymer_three_cu"
                / "resp_models"
                / f"{model_id}_resp.inp"
            ).read_text(encoding="utf-8")
            for directive in (
                "! B3LYP 6-311++G(d,p) RESP TightSCF",
                "%pal nprocs 8 end",
                "%chelpg",
                "RESPPENALTY HYPERBOLIC",
            ):
                if directive not in inp_text:
                    print(
                        f"FAIL whole-CRU RESP input {model_id} missing {directive}"
                    )
                    return 2
        if importlib.util.find_spec("foyer") is not None:
            for name in [
                "ordinary_residue_atom_types.csv",
                "crosslinked_residue_atom_types.csv",
                "ordinary_foyer_typing_audit.json",
                "crosslinked_foyer_typing_audit.json",
                "foyer_overlay/aryl_ester_overlay_audit.json",
            ]:
                if not (Path(tmp) / "copolymer_three_cu" / name).exists():
                    print(f"FAIL missing three-CU Foyer artifact {name}")
                    return 2
            schema = load_copolymer_schema(Path(tmp) / "copolymer_three_cu")
            if (
                schema["expected_atom_counts"]
                != {"CRS": 30, "CRN": 29, "CRE": 30, "CRB": 27, "XLK": 16}
                or schema["backbone"] != {
                    "head_atom": "C01",
                    "tail_atom": "C22",
                    "branch_head_atom": "C01",
                    "branch_tail_atom": "C22",
                }
                or [row["branch_atom"] for row in schema["special_bonds"]]
                != ["C21", "C21"]
                or [row["linker_atom"] for row in schema["special_bonds"]]
                != ["OX1", "OX4"]
            ):
                print(f"FAIL graph-derived copolymer schema: {schema}")
                return 2
            raw_probe = build_copolymer_target(
                Path(tmp) / "copolymer_three_cu",
                chain_count=4,
                crus_per_chain=20,
                crosslink_count=4,
            )
            if (
                not raw_probe["success"]
                or raw_probe["residue_counts"]
                != {"CRS": 4, "CRN": 64, "CRE": 4, "CRB": 8, "XLK": 4}
                or raw_probe["special_bond_endpoint_count"] != 8
                or not raw_probe["chain_graph_connected"]
            ):
                print(f"FAIL parameterized copolymer raw probe: {raw_probe}")
                return 2
        try:
            write_copolymer_input_package(
                Path(tmp) / "copolymer_bad_charge_count",
                name="COP3",
                cru=["[*]CC[*]", "[*]CC[*]", "[*]CC[*]"],
                branching_residue="[*]C[*]C[*]",
                branching_index=2,
                crosslinker="[*]CC[*]",
                cu_charge=[0, 0],
            )
        except ValueError:
            pass
        else:
            print("FAIL mismatched --CU-charge count was accepted")
            return 2
        try:
            write_copolymer_input_package(
                Path(tmp) / "copolymer_bad_branch_index",
                name="COP3",
                cru=["[*]CC[*]", "[*]CC[*]", "[*]CC[*]"],
                branching_residue="[*]C[*]C[*]",
                branching_index=3,
                crosslinker="[*]CC[*]",
                cu_charge=[0, 0, 0],
            )
        except ValueError:
            pass
        else:
            print("FAIL out-of-range --branching-index was accepted")
            return 2

        pe_arom_raw = write_pe_aromatic_crosslink_input_package(
            Path(tmp) / "pe_aromatic_raw_input",
            polymer_name="PE",
            normal_repeat_residue="[*]CC[*]",
            branching_residue="[*]C[*]C[*]",
            crosslinker="[*]c1ccc([*])ccc1",
            normal_repeat_residue_charge=0,
            crosslinker_charge=0,
        )
        if pe_arom_raw["passed"]:
            print("FAIL invalid user aromatic crosslinker should not pass without explicit suggested-form approval")
            return 2
        raw_port_map = Path(tmp) / "pe_aromatic_raw_input" / "normalized_port_map.json"
        if not raw_port_map.exists():
            print("FAIL missing aromatic raw input port audit")
            return 2
        pe_arom = write_pe_aromatic_crosslink_input_package(
            Path(tmp) / "pe_aromatic_suggested",
            polymer_name="PE",
            normal_repeat_residue="[*]CC[*]",
            branching_residue="[*]C[*]C[*]",
            crosslinker="[*]c1ccc([*])ccc1",
            normal_repeat_residue_charge=0,
            crosslinker_charge=0,
            use_suggested_crosslinker=True,
        )
        if not pe_arom["passed"]:
            print(f"FAIL PE aromatic planning package with suggested crosslinker: {pe_arom}")
            return 2
        required_aromatic = [
            "chemical_input_audit.json",
            "normalized_port_map.json",
            "residue_state_plan.json",
            "ordinary_atom_typing_model_audit.json",
            "crosslinked_atom_typing_model_audit.json",
            "foyer_typing_audit.json",
            "crosslinked_foyer_typing_audit.json",
            "resp_model_plan.json",
            "resp_equivalent_atoms.json",
            "resp_charge_constraints.json",
            "residue_charge_table.csv",
            "rtp_generation_audit.json",
            "specbond_generation_audit.json",
            "parameter_completeness_report.csv",
            "crosslink_selection_report.csv",
            "crosslink_insertion_map.csv",
            "pdb2gmx_special_bond_check.csv",
            "cleanup_loop_summary.csv",
            "final_qc.json",
            "run_manifest.json",
            "atom_type_override_candidates.json",
            "atom_type_override_candidates.csv",
        ]
        for name in required_aromatic:
            if not (Path(tmp) / "pe_aromatic_suggested" / name).exists():
                print(f"FAIL missing PE aromatic planning artifact {name}")
                return 2
        for model_id in [
            "starting_residue_resp",
            "normal_residue_resp",
            "ending_residue_resp",
            "crosslinked_residue_resp",
        ]:
            for suffix in [".xyz", ".inp", "_graph.json"]:
                if not (Path(tmp) / "pe_aromatic_suggested" / "resp_models" / f"{model_id}{suffix}").exists():
                    print(f"FAIL missing PE aromatic RESP model artifact {model_id}{suffix}")
                    return 2

        paths = write_blueprints(Path(tmp))
        if len(paths) != 3:
            print(f"FAIL expected 3 blueprint outputs, got {len(paths)}")
            return 2
        for path in paths:
            if not path.exists():
                print(f"FAIL missing blueprint output {path}")
                return 2
        snapshot = create_reference_snapshot(ReferencePaths(project_root=project_root), Path(tmp) / "snapshot")
        if not snapshot["passed"]:
            print(f"FAIL snapshot missing required files: {snapshot['missing_required']}")
            return 2
        native = audit_native_regressions(ReferencePaths(project_root=project_root), Path(tmp) / "native_regression")
        if not native["passed"]:
            print(f"FAIL native regression audit: {native['json']}")
            return 2

    print("smoke tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
