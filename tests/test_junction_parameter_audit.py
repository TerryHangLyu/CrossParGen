from pathlib import Path

from crosspargen.junction_parameter_audit import (
    _defaults,
    _parse_topology,
    _source_for_interaction,
)


def test_parse_topology_separates_propers_and_macro_impropers(tmp_path: Path) -> None:
    top = tmp_path / "test.top"
    top.write_text(
        """[ atoms ]
1 opls_135 1 RES C1 1 0.0 12.011
2 xpoly_clp_na 1 RES N1 1 0.0 14.007
3 opls_193 2 XLK C2 2 0.0 12.011
4 opls_154 2 XLK O1 2 0.0 15.999
[ bonds ]
1 2 1
2 3 1
3 4 1
[ pairs ]
1 4 1
[ angles ]
1 2 3 1
[ dihedrals ]
1 2 3 4 3
[ dihedrals ]
1 2 3 4 1 improper_Z_CA_X_Y
""",
        encoding="utf-8",
    )
    parsed = _parse_topology(top)
    assert len(parsed["atoms"]) == 4
    assert len(parsed["propers"]) == 1
    assert len(parsed["impropers"]) == 1


def test_defaults_parser(tmp_path: Path) -> None:
    forcefield = tmp_path / "forcefield.itp"
    forcefield.write_text("[ defaults ]\n1 3 yes 0.5 0.5\n", encoding="utf-8")
    result = _defaults(forcefield)
    assert result["combination_rule"] == 3
    assert result["fudge_lj"] == 0.5
    assert result["fudge_qq"] == 0.5


def test_missing_junction_class_requires_qm() -> None:
    missing = {("proper", ("CO", "CT", "XINA", "XICR"))}
    source, _ = _source_for_interaction(
        "proper", ("XICR", "XINA", "CT", "CO"), missing, set()
    )
    assert source == "qm_fitting_required"


def test_accepted_angle_scan_is_qm_fitted() -> None:
    accepted = {("angle", ("CO", "CT", "XINA"))}
    source, _ = _source_for_interaction(
        "angle", ("XINA", "CT", "CO"), set(), accepted
    )
    assert source == "qm_fitted"
