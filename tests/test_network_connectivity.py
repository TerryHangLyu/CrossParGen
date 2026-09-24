from pathlib import Path

from crosspargen.topology import audit_network_connectivity, write_expanded_qc_topology


def _gro_line(atom_id: int, resid: int, resname: str, atomname: str) -> str:
    return (
        f"{resid:5d}{resname:<5s}{atomname:>5s}{atom_id:5d}"
        f"{0.1 * atom_id:8.3f}{0.0:8.3f}{0.0:8.3f}"
    )


def _write_case(tmp_path: Path, *, connect_second_chain: bool) -> tuple[Path, Path]:
    top = tmp_path / "topol.top"
    final_bond = "3 4\n" if connect_second_chain else ""
    top.write_text(
        "[ atoms ]\n"
        "1 opls 1 POL C1 1 0 12\n"
        "2 opls 1 POL C2 1 0 12\n"
        "3 opls 2 XLK X1 2 0 12\n"
        "4 opls 3 POL C3 3 0 12\n"
        "5 opls 4 CL CL 4 -1 35\n"
        "[ bonds ]\n1 2\n2 3\n"
        + final_bond,
        encoding="utf-8",
    )
    gro = tmp_path / "conf.gro"
    gro.write_text(
        "test\n5\n"
        + "\n".join(
            [
                _gro_line(1, 1, "POL", "C1"),
                _gro_line(2, 1, "POL", "C2"),
                _gro_line(3, 2, "XLK", "X1"),
                _gro_line(4, 3, "POL", "C3"),
                _gro_line(5, 4, "CL", "CL"),
            ]
        )
        + "\n  2.0 2.0 2.0\n",
        encoding="utf-8",
    )
    return top, gro


def test_connected_network_excludes_chloride_and_checks_linker_valence(tmp_path: Path) -> None:
    top, gro = _write_case(tmp_path, connect_second_chain=True)
    audit = audit_network_connectivity(top, gro)

    assert audit["accepted"]
    assert audit["gro_excluded_atom_counts"] == {"CL": 1}
    assert audit["network_atom_count"] == 4
    assert audit["component_count"] == 1
    assert audit["component_sizes"] == [4]
    assert audit["crosslinker_residue_count"] == 1
    assert audit["crosslinkers_with_wrong_external_bond_count"] == []


def test_disconnected_network_fails_connectivity_gate(tmp_path: Path) -> None:
    top, gro = _write_case(tmp_path, connect_second_chain=False)
    audit = audit_network_connectivity(top, gro)

    assert not audit["accepted"]
    assert audit["component_count"] == 2
    assert audit["component_sizes"] == [3, 1]
    assert len(audit["crosslinkers_with_wrong_external_bond_count"]) == 1


def test_ordinary_topology_accepts_expected_disconnected_chain_count(
    tmp_path: Path,
) -> None:
    top = tmp_path / "topol.top"
    chain = tmp_path / "chain.itp"
    chain.write_text(
        "[ moleculetype ]\nPOL 3\n"
        "[ atoms ]\n"
        "1 opls 1 POL C1 1 0 12\n"
        "2 opls 1 POL C2 1 0 12\n"
        "[ bonds ]\n1 2\n",
        encoding="utf-8",
    )
    top.write_text(
        '#include "chain.itp"\n[ system ]\nordinary\n'
        "[ molecules ]\nPOL 2\n",
        encoding="utf-8",
    )
    gro = tmp_path / "conf.gro"
    gro.write_text(
        "ordinary\n4\n"
        + "\n".join(
            [
                _gro_line(1, 1, "POL", "C1"),
                _gro_line(2, 1, "POL", "C2"),
                _gro_line(3, 2, "POL", "C1"),
                _gro_line(4, 2, "POL", "C2"),
            ]
        )
        + "\n  2.0 2.0 2.0\n",
        encoding="utf-8",
    )

    audit = audit_network_connectivity(
        top,
        gro,
        crosslinker_resname=None,
        expected_component_count=2,
    )

    assert audit["accepted"] is True
    assert audit["component_count"] == 2
    assert audit["topology_parser"]["mode"] == "molecule_templates_expanded"


def test_qc_topology_expands_molecule_local_interactions(tmp_path: Path) -> None:
    chain = tmp_path / "chain.itp"
    chain.write_text(
        "[ moleculetype ]\nPOL 3\n"
        "[ atoms ]\n"
        "1 opls_A 1 POL C1 1 -0.1 12\n"
        "2 opls_B 1 POL C2 1 0.1 12\n"
        "[ bonds ]\n1 2 1 0.15 1000\n"
        "[ angles ]\n1 2 1 1 109.5 300\n"
        "[ dihedrals ]\n1 2 1 2 2 improper_Z_CA_X_Y\n",
        encoding="utf-8",
    )
    top = tmp_path / "topol.top"
    top.write_text(
        '#include "chain.itp"\n[ system ]\ntest\n[ molecules ]\nPOL 2\n',
        encoding="utf-8",
    )
    expanded = tmp_path / "expanded.top"

    audit = write_expanded_qc_topology(top, expanded)
    text = expanded.read_text(encoding="utf-8")

    assert audit["atom_count"] == 4
    assert audit["bond_count"] == 2
    assert audit["angle_count"] == 2
    assert audit["dihedral_count"] == 2
    assert "3 opls_A 2 POL C1 2 -0.1 12" in text
    assert "3 4 1 0.15 1000" in text
    assert "3 4 3 1 109.5 300" in text
    assert "3 4 3 4 2 improper_Z_CA_X_Y" in text
