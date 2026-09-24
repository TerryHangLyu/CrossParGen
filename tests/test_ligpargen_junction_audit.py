from pathlib import Path

from crosspargen.ligpargen_junction_audit import (
    map_ligpargen_to_rdkit,
    parse_ligpargen_itp,
)


def test_parse_and_graph_map_small_ligpargen_itp(tmp_path: Path) -> None:
    source = tmp_path / "probe.itp"
    source.write_text(
        """[ atomtypes ]
opls_1 CT 12.011 0 A 0.35 0.2
opls_2 HC 1.008 0 A 0.25 0.1
[ defaults ]
1 3 yes 0.5 0.5
[ atoms ]
1 opls_1 1 X C01 1 0.0 12.011
2 opls_1 1 X C02 1 0.0 12.011
3 opls_2 1 X H03 1 0.0 1.008
4 opls_2 1 X H04 1 0.0 1.008
5 opls_2 1 X H05 1 0.0 1.008
6 opls_2 1 X H06 1 0.0 1.008
7 opls_2 1 X H07 1 0.0 1.008
8 opls_2 1 X H08 1 0.0 1.008
[ bonds ]
1 2 1 0.153 200
1 3 1 0.109 200
1 4 1 0.109 200
1 5 1 0.109 200
2 6 1 0.109 200
2 7 1 0.109 200
2 8 1 0.109 200
[ angles ]
3 1 2 1 109.5 300
[ dihedrals ]
3 1 2 6 3 0 1 2 3 0 0
[ pairs ]
3 6 1
""",
        encoding="utf-8",
    )
    parsed = parse_ligpargen_itp(source)
    mapping = map_ligpargen_to_rdkit("CC", parsed)
    assert len(mapping) == 8
    assert len(parsed["propers"]) == 1
    assert len(parsed["bond_terms"]) == 7
    assert len(parsed["angles"]) == 1
    assert parsed["defaults"]["combination_rule"] == 3
    assert parsed["pairs"] == [(2, 5)]
