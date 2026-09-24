from pathlib import Path

from crosspargen.qforce_constrained_dihedral import (
    canonical_atom_quartet,
    canonical_quartet,
    parse_gromacs_rb_rows,
    resolve_gromacs_rb,
)


def test_rb_resolver_prefers_exact_over_wildcard_and_last_equal_match(
    tmp_path: Path,
) -> None:
    source = tmp_path / "ffbonded.itp"
    source.write_text(
        """[ dihedraltypes ]
X  CT CT X  3  1 2 3 4 5 6
CT CT CT HC 3  7 8 9 10 11 12
CT CT CT HC 3  13 14 15 16 17 18
""",
        encoding="utf-8",
    )
    rows = parse_gromacs_rb_rows(source)
    resolved, candidates = resolve_gromacs_rb(("HC", "CT", "CT", "CT"), rows)
    assert len(candidates) == 3
    assert resolved is not None
    assert resolved.coefficients == (13.0, 14.0, 15.0, 16.0, 17.0, 18.0)


def test_canonical_quartet_merges_reversed_order() -> None:
    assert canonical_quartet(("HC", "CT", "CT", "NA")) == canonical_quartet(
        ("NA", "CT", "CT", "HC")
    )
    assert canonical_atom_quartet((13, 6, 0, 1)) == canonical_atom_quartet(
        (1, 0, 6, 13)
    )
