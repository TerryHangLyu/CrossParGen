from __future__ import annotations

from pathlib import Path

from crosspargen.chemical_input import _parse_last_json_line
from crosspargen.copolymer_input import (
    prepare_aryl_ester_foyer_xml,
    prepare_copolymer_foyer_xml,
)


def test_parse_last_json_line_ignores_foyer_log_message() -> None:
    stdout = 'foyer.forcefield - WARNING - incomplete impropers\n[{"type": "opls_465"}]\n'
    assert _parse_last_json_line(stdout) == [{"type": "opls_465"}]


def test_modern_foyer_definitions_are_not_overwritten(tmp_path: Path) -> None:
    source = tmp_path / "modern.xml"
    source.write_text(
        "\n".join(
            [
                '<Type name="opls_466" class="O_2" def="modern-466"/>',
                '<Type name="opls_467" class="OS" def="modern-467"/>',
                '<Type name="opls_471" class="C" def="modern-471"/>',
            ]
        ),
        encoding="utf-8",
    )

    effective, audit = prepare_aryl_ester_foyer_xml(source, tmp_path / "output")

    assert effective == source
    assert audit["accepted"] is True
    assert audit["applied"] is False
    assert all(count == 0 for count in audit["replacement_counts"].values())
    assert "modern-466" in source.read_text(encoding="utf-8")


def test_legacy_blank_definitions_receive_overlay(tmp_path: Path) -> None:
    source = tmp_path / "legacy.xml"
    source.write_text(
        "\n".join(
            [
                '<Type name="opls_466" class="opls_466"/>',
                '<Type name="opls_467" class="opls_467"/>',
                '<Type name="opls_471" class="opls_471"/>',
            ]
        ),
        encoding="utf-8",
    )

    effective, audit = prepare_aryl_ester_foyer_xml(source, tmp_path / "output")

    assert effective != source
    assert audit["accepted"] is True
    assert audit["applied"] is True
    assert all(count == 1 for count in audit["replacement_counts"].values())
    effective_text = effective.read_text(encoding="utf-8")
    assert 'def="[C;X3]' in effective_text
    assert 'name="opls_466" class="O_2"' in effective_text
    assert audit["validation_level"] == "provisional"


def test_heteroaromatic_and_sulfonate_native_types_receive_audited_smarts(
    tmp_path: Path,
) -> None:
    source = tmp_path / "oplsaa.xml"
    source.write_text(
        "\n".join(
            [
                "<ForceField>",
                "<AtomTypes>",
                '<Type name="opls_137" class="CT" def="legacy-alkane"/>',
                '<Type name="opls_542" class="NA" def="legacy-pyrrole"/>',
                '<Type name="opls_557" class="opls_557"/>',
                '<Type name="opls_558" class="opls_558"/>',
                '<Type name="opls_559" class="opls_559"/>',
                '<Type name="opls_560" class="opls_560"/>',
                '<Type name="opls_561" class="opls_561"/>',
                '<Type name="opls_562" class="opls_562"/>',
                '<Type name="opls_563" class="opls_563"/>',
                '<Type name="opls_564" class="opls_564"/>',
                '<Type name="opls_565" class="opls_565"/>',
                '<Type name="opls_474" class="opls_474"/>',
                '<Type name="opls_475" class="opls_475"/>',
                '<Type name="opls_908" class="CT" def="legacy-amine"/>',
                "</AtomTypes>",
                "<NonbondedForce>",
                "</NonbondedForce>",
                "</ForceField>",
            ]
        ),
        encoding="utf-8",
    )
    selected = {
        "opls_137", "opls_542", "opls_557", "opls_558", "opls_559",
        "opls_560", "opls_561", "opls_562", "opls_563", "opls_564",
        "opls_565", "opls_474", "opls_475", "opls_908",
    }

    effective, audit = prepare_copolymer_foyer_xml(
        source, tmp_path / "output", atom_types=selected
    )

    text = effective.read_text(encoding="utf-8")
    assert audit["accepted"] is True
    assert set(audit["applied_atom_types"]) == selected | {
        "xpoly_opls_557_terminal",
        "xpoly_opls_908_aromatic_ring5_n",
        "xpoly_opls_911_aromatic_ring5_n",
        "xpoly_opls_908_aromatic_ring6_n",
        "xpoly_opls_911_aromatic_ring6_n",
    }
    assert 'name="opls_557" class="NA"' in text
    assert 'name="opls_474" class="SY"' in text
    assert audit["overlay_classifications"]["opls_557"].endswith(
        "generated_smarts_assignment"
    )
    assert audit["overlay_classifications"]["opls_474"].endswith(
        "chemical_analog_smarts_assignment"
    )
    assert audit["foyer_context_aliases"]["xpoly_opls_557_terminal"][
        "gromacs_atom_type"
    ] == "opls_557"
    assert audit["foyer_context_aliases"]["xpoly_opls_908_aromatic_ring5_n"][
        "gromacs_atom_type"
    ] == "opls_908"
    assert audit["foyer_context_aliases"]["xpoly_opls_911_aromatic_ring6_n"][
        "gromacs_atom_type"
    ] == "opls_911"
    assert "tertiary aliphatic amines" in text
