from pathlib import Path

from crosspargen.bonded_qforce_audit import audit_qforce_probe


def test_qforce_probe_requires_exact_projected_type_order(tmp_path: Path) -> None:
    settings = tmp_path / "settings.ini"
    settings.write_text(
        """[ff]
lennard_jones = ext
ext_lj_fudge = 0.5
ext_q_fudge = 0.5
ext_comb_rule = 3
[qm]
charge = 1
multiplicity = 1
[terms]
urey = no
""",
        encoding="utf-8",
    )
    projected = tmp_path / "types.csv"
    projected.write_text("active_type\nT1\nT2\n", encoding="utf-8")
    external = tmp_path / "ext_lj"
    external.write_text("T1\nT2\n", encoding="utf-8")
    ffnonbonded = tmp_path / "ffnonbonded.itp"
    ffnonbonded.write_text(
        "[ atomtypes ]\nT1  C  6 12.0 0 A 0.3 0.2\nT2 H 1 1.0 0 A 0.2 0.1\n",
        encoding="utf-8",
    )
    hessian_input = tmp_path / "model.inp"
    hessian_input.write_text(
        "* xyz 1 1\nC 0 0 0\nH 0 0 1\n*\n%pal nprocs 8 end\n",
        encoding="utf-8",
    )
    audit = audit_qforce_probe(
        settings, projected, external, ffnonbonded, hessian_input
    )
    assert audit["checks"]["projected_type_order_exact"] is True
    assert audit["checks"]["all_external_types_in_gromacs"] is True

    external.write_text("T2\nT1\n", encoding="utf-8")
    mismatch = audit_qforce_probe(
        settings, projected, external, ffnonbonded, hessian_input
    )
    assert mismatch["accepted"] is False
    assert mismatch["checks"]["projected_type_order_exact"] is False


def test_qforce_probe_accepts_xyzfile_charge_and_multiplicity_syntax(
    tmp_path: Path,
) -> None:
    settings = tmp_path / "settings.ini"
    settings.write_text(
        """[ff]
lennard_jones = ext
ext_lj_fudge = 0.5
ext_q_fudge = 0.5
ext_comb_rule = 3
[qm]
charge = 0
multiplicity = 1
[terms]
urey = no
""",
        encoding="utf-8",
    )
    projected = tmp_path / "types.csv"
    projected.write_text("active_type\nT1\n", encoding="utf-8")
    external = tmp_path / "ext_lj"
    external.write_text("T1\n", encoding="utf-8")
    ffnonbonded = tmp_path / "ffnonbonded.itp"
    ffnonbonded.write_text(
        "[ atomtypes ]\nT1 C 6 12.0 0 A 0.3 0.2\n", encoding="utf-8"
    )
    hessian_input = tmp_path / "model.inp"
    hessian_input.write_text(
        "* xyzfile 0 1 model.xyz\n%pal nprocs 8 end\n", encoding="utf-8"
    )
    audit = audit_qforce_probe(
        settings,
        projected,
        external,
        ffnonbonded,
        hessian_input,
        expected_charge=0,
    )
    assert audit["checks"]["input_net_charge_matches_expected"] is True
    assert audit["checks"]["singlet_multiplicity"] is True
