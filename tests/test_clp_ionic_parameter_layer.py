from __future__ import annotations

import math

from crosspargen.clp_ionic_parameter_layer import (
    apply_state_specific_type_remap,
    install_gromacs_parameter_layer,
    opls_fourier_to_rb,
    verify_vendored_clp_sources,
)


def test_opls_fourier_f2_converts_to_expected_rb_coefficients() -> None:
    assert opls_fourier_to_rb(0.0, 19.46, 0.0, 0.0) == (
        19.46,
        0.0,
        -19.46,
        -0.0,
        -0.0,
        0.0,
    )


def test_opls_fourier_and_rb_energies_are_equivalent() -> None:
    f1, f2, f3, f4 = -7.1535, 6.1064, 0.7939, 0.0
    c0, c1, c2, c3, c4, c5 = opls_fourier_to_rb(f1, f2, f3, f4)
    for phi_degrees in range(-180, 181, 15):
        phi = math.radians(phi_degrees)
        fourier = 0.5 * (
            f1 * (1.0 + math.cos(phi))
            + f2 * (1.0 - math.cos(2.0 * phi))
            + f3 * (1.0 + math.cos(3.0 * phi))
            + f4 * (1.0 - math.cos(4.0 * phi))
        )
        psi_cos = math.cos(phi - math.pi)
        rb = (
            c0 + c1 * psi_cos + c2 * psi_cos**2 + c3 * psi_cos**3
            + c4 * psi_cos**4 + c5 * psi_cos**5
        )
        assert math.isclose(fourier, rb, abs_tol=1.0e-12)


def test_state_remap_changes_only_positive_ring_and_sulfonate(tmp_path) -> None:
    rows = [
        {
            "target_state": "NEUTRAL",
            "rtp_atom_name": "N1",
            "element": "N",
            "atom_type": "opls_557",
            "positive_aromatic_ring_context": "False",
        },
        {
            "target_state": "IONIC",
            "rtp_atom_name": "N1",
            "element": "N",
            "atom_type": "opls_557",
            "positive_aromatic_ring_context": "True",
        },
        {
            "target_state": "IONIC",
            "rtp_atom_name": "N2",
            "element": "N",
            "atom_type": "opls_559",
            "positive_aromatic_ring_context": "True",
        },
        {
            "target_state": "IONIC",
            "rtp_atom_name": "S1",
            "element": "S",
            "atom_type": "opls_474",
            "positive_aromatic_ring_context": "False",
        },
    ]

    audit = apply_state_specific_type_remap(rows, tmp_path)

    assert rows[0]["atom_type"] == "opls_557"
    assert rows[1]["atom_type"] == "xpoly_clp_na"
    assert rows[2]["atom_type"] == "xpoly_clp_na"
    assert rows[3]["atom_type"] == "xpoly_clp_so"
    assert audit["assignment_count"] == 3
    assert audit["accepted"] is True


def test_pyridinium_graph_context_is_typed_but_neutral_pyridine_is_not(
    tmp_path,
) -> None:
    rows = [
        {
            "target_state": "PYRIDINIUM",
            "rtp_atom_name": "N1",
            "element": "N",
            "formal_charge": "1",
            "atom_type": "",
            "positive_aromatic_ring_context": "True",
            "positive_aromatic_ring_sizes": "6",
            "positive_aromatic_ring_nitrogen_counts": "1",
        },
        {
            "target_state": "PYRIDINIUM",
            "rtp_atom_name": "C2",
            "element": "C",
            "formal_charge": "0",
            "atom_type": "opls_521",
            "positive_aromatic_ring_context": "True",
            "positive_aromatic_ring_sizes": "6",
            "positive_aromatic_ring_nitrogen_counts": "1",
        },
        {
            "target_state": "PYRIDINIUM",
            "rtp_atom_name": "H2",
            "element": "H",
            "formal_charge": "0",
            "atom_type": "opls_524",
            "positive_aromatic_ring_context": "True",
            "positive_aromatic_ring_sizes": "6",
            "positive_aromatic_ring_nitrogen_counts": "1",
        },
        {
            "target_state": "PYRIDINE",
            "rtp_atom_name": "N1",
            "element": "N",
            "formal_charge": "0",
            "atom_type": "opls_520",
            "positive_aromatic_ring_context": "False",
            "positive_aromatic_ring_sizes": "",
            "positive_aromatic_ring_nitrogen_counts": "",
        },
    ]

    audit = apply_state_specific_type_remap(rows, tmp_path)

    assert [row["atom_type"] for row in rows] == [
        "xpoly_clp_pyn",
        "xpoly_clp_pyca",
        "xpoly_clp_pyha",
        "opls_520",
    ]
    assert audit["assignment_count"] == 3
    assert audit["pyridinium_source_doi"] == "10.1021/jp063901o"


def test_vendored_clp_sources_match_pinned_upstream_hashes() -> None:
    audit = verify_vendored_clp_sources()
    assert audit["accepted"] is True
    assert audit["repository_commit"] == "3107c0d6158daf97c90ce418840b1b4874f5af98"
    assert len(audit["files"]) == 5


def test_pyridinium_layer_installs_exact_clp_nonbonded_and_bonded_rows(
    tmp_path,
) -> None:
    ff_dir = tmp_path / "test.ff"
    ff_dir.mkdir()
    (ff_dir / "atomtypes.atp").write_text("opls_135 12.011\n")
    (ff_dir / "ffnonbonded.itp").write_text("[ atomtypes ]\n")
    (ff_dir / "ffbonded.itp").write_text("[ bondtypes ]\n")

    audit = install_gromacs_parameter_layer(
        ff_dir,
        tmp_path,
        {"xpoly_clp_pyn", "xpoly_clp_pyca", "xpoly_clp_pyha"},
    )

    nonbonded = (ff_dir / "ffnonbonded.itp").read_text()
    bonded = (ff_dir / "ffbonded.itp").read_text()
    normalized_nonbonded = [" ".join(line.split()) for line in nonbonded.splitlines()]
    normalized_bonded = [" ".join(line.split()) for line in bonded.splitlines()]
    assert audit["accepted"] is True
    assert audit["charge_policy"].startswith("CrossParGen RESP")
    assert any(line.startswith("xpoly_clp_pyn XPYN 7") for line in normalized_nonbonded)
    assert any(line.startswith("xpoly_clp_pyca CA 6") for line in normalized_nonbonded)
    assert "3.25000000e-01 7.11280000e-01" in nonbonded
    assert any(line.startswith("CA XPYN 1 0.134000 404200.0000") for line in normalized_bonded)
    assert any(line.startswith("CA XPYN CA 1 120.4000 585.8000") for line in normalized_bonded)
    assert any(line.startswith("XPYN CA CA CA 3") for line in normalized_bonded)
    assert any(
        line.startswith(
            "XPYN CT CT CT 3 -1.17695 1.93595 -3.16420 2.40520"
        )
        for line in normalized_bonded
    )
    assert any(
        line.startswith(
            "XPYN CT CT HC 3 0.18350 0.55050 0.00000 -0.73400"
        )
        for line in normalized_bonded
    )
    assert "documented analogue" in audit["pyridinium_bonded_parameter_policy"]
    assert audit["opls_gromacs_compatibility"]["fudge_lj"] == 0.5
    assert audit["opls_gromacs_compatibility"]["fudge_qq"] == 0.5
