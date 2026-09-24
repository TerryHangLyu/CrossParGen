from pathlib import Path

from crosspargen.acpype_opls_candidate import parse_acpype_opls_itp


def test_parse_acpype_periodic_terms_and_pairs(tmp_path: Path) -> None:
    source = tmp_path / "candidate.itp"
    source.write_text(
        """[ atoms ]
1 opls_135 1 MOL C1 1 0.0 12.011
2 opls_135 1 MOL C2 2 0.0 12.011
3 opls_154 1 MOL O3 3 0.0 15.999
4 opls_155 1 MOL H4 4 0.0 1.008
[ pairs ]
1 4 1
[ dihedrals ] ; propers
1 2 3 4 9 0.0 1.5 1
1 2 3 4 9 180.0 2.5 2
[ dihedrals ] ; impropers
1 2 3 4 4 180.0 4.6024 2
""",
        encoding="utf-8",
    )
    parsed = parse_acpype_opls_itp(source)
    assert parsed["pairs"] == [(0, 3)]
    assert parsed["periodic"][(0, 1, 2, 3)] == [
        (0.0, 1.5, 1),
        (180.0, 2.5, 2),
    ]


def test_parse_acpype_annotated_periodic_term(tmp_path: Path) -> None:
    source = tmp_path / "annotated.itp"
    source.write_text(
        """[ dihedrals ] ; propers
1 2 3 4 9 ; 180.0 2.5 2 ; C1-C2-C3-C4
""",
        encoding="utf-8",
    )
    parsed = parse_acpype_opls_itp(source)
    assert parsed["periodic"][(0, 1, 2, 3)] == [(180.0, 2.5, 2)]
