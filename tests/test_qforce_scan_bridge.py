from pathlib import Path

from crosspargen.qforce_scan_bridge import bridge_scan_to_qforce_fragment


def _xyz(path: Path, frames: list[list[tuple[str, float, float, float]]]) -> None:
    blocks = []
    for frame in frames:
        blocks.append(
            f"{len(frame)}\ntest\n"
            + "\n".join(f"{e} {x} {y} {z}" for e, x, y, z in frame)
        )
    path.write_text("\n>\n".join(blocks) + "\n", encoding="utf-8")


def test_qforce_scan_bridge_preserves_bond_and_energies(tmp_path: Path) -> None:
    frame = [
        ("H", 0.0, 1.0, 0.0),
        ("C", 0.0, 0.0, 0.0),
        ("C", 1.0, 0.0, 0.0),
        ("N", 1.0, 1.0, 0.2),
    ]
    source = tmp_path / "source.xyz"
    _xyz(source, [frame])
    allxyz = tmp_path / "scan.allxyz"
    _xyz(allxyz, [frame, frame])
    fragment = tmp_path / "fragment.xyz"
    _xyz(fragment, [[frame[index] for index in [2, 1, 0, 3]]])
    fragment_input = tmp_path / "frag.inp"
    fragment_input.write_text("%geom Scan\nD 2 1 0 3 = 0, 180, 2\nend\n", encoding="utf-8")
    energies = tmp_path / "energies.dat"
    energies.write_text("0 -10.0\n180 -9.0\n", encoding="utf-8")
    typed = tmp_path / "typed.csv"
    typed.write_text(
        "gromacs_bonded_class\nHC\nCT\nCT\nNA\n", encoding="utf-8"
    )
    scan_audit = tmp_path / "scan.json"
    scan_audit.write_text('{"accepted": true}\n', encoding="utf-8")
    charge = tmp_path / "charge.pc_chelpg"
    charge.write_text("4\n# q\n0 0\n1 0\n2 0\n3 0\n", encoding="utf-8")
    audit = bridge_scan_to_qforce_fragment(
        accepted_scan_audit=scan_audit,
        source_reference_xyz=source,
        source_allxyz=allxyz,
        source_energy_dat=energies,
        source_typed_atoms=typed,
        source_scan_indices=[0, 1, 2, 3],
        fragment_coords_xyz=fragment,
        fragment_input=fragment_input,
        parser_charge_file=charge,
        output_dir=tmp_path / "out",
        fragment_id="target~1",
        expected_class_tuple=["HC", "CT", "CT", "NA"],
        expected_steps=2,
    )
    assert audit["accepted"] is True
    assert audit["fragment_scan_mapped_to_source"][1:3] == [1, 2]
    assert audit["energies_hartree"] == [-10.0, -9.0]
