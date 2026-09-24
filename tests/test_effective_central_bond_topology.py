from __future__ import annotations

import csv
import json
from pathlib import Path

from crosspargen.effective_central_bond_topology import (
    BEGIN_MARKER,
    export_effective_parameter_spec,
    install_effective_central_bond_parameters,
)


def _write_fixture(tmp_path: Path) -> tuple[Path, Path, Path, Path]:
    ffnonbonded = tmp_path / "ffnonbonded.itp"
    ffnonbonded.write_text(
        """[ atomtypes ]
TCR XICR 12.0 0 A 0.3 0.2
TCW XICW 12.0 0 A 0.3 0.2
TNA XINA 14.0 0 A 0.3 0.2
TN NA 14.0 0 A 0.3 0.2
TCT CT 12.0 0 A 0.3 0.2
TCO CO 12.0 0 A 0.3 0.2
TOH OH 16.0 0 A 0.3 0.2
THO HO 1.0 0 A 0.1 0.1
THC HC 1.0 0 A 0.1 0.1
""",
        encoding="utf-8",
    )
    topology = tmp_path / "topol.top"
    topology.write_text(
        """[ moleculetype ]
X 3
[ atoms ]
1 TCR 1 B01 CR 1 0.0 12.0
2 TCW 1 B01 CW 2 0.0 12.0
3 TNA 1 B01 NA 3 0.0 14.0
4 TCT 2 XLK CT 4 0.0 12.0
5 TCO 2 XLK CO 5 0.0 12.0
6 TOH 2 XLK OH 6 0.0 16.0
7 THO 2 XLK HO 7 0.0 1.0
8 THC 2 XLK H1 8 0.0 1.0
9 THC 3 N01 H1 9 0.0 1.0
10 TCT 3 N01 C1 10 0.0 12.0
11 TCT 4 N01 C2 11 0.0 12.0
12 TN 4 N01 N1 12 0.0 14.0
13 THC 3 N01 H2 13 0.0 1.0
[ bonds ]
1 3 1
2 3 1
3 4 1
4 5 1
4 8 1
5 6 1
6 7 1
9 10 1
10 11 1
11 12 1
13 10 1
[ pairs ]
1 5 1
3 6 1
[ angles ]
3 4 5 1
[ dihedrals ]
1 3 4 5 3
2 3 4 5 3
3 4 5 6 3
8 4 5 6 3
4 5 6 7 3
8 4 5 3 3 0 0 0 0 0 0
9 10 11 12 3
13 10 11 12 3
[ system ]
fixture
[ molecules ]
X 1
""",
        encoding="utf-8",
    )
    insertion = tmp_path / "insertion.csv"
    with insertion.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["polymer_atom_serial", "linker_atom_serial"],
        )
        writer.writeheader()
        writer.writerow({"polymer_atom_serial": 3, "linker_atom_serial": 4})
    spec = tmp_path / "spec.json"
    spec.write_text(
        json.dumps(
            {
                "accepted": True,
                "angle_overrides": [
                    {
                        "classes": ["XINA", "CT", "CO"],
                        "equilibrium_angle_degrees": 112.7,
                        "force_constant_kj_mol_rad2": 734.3,
                    }
                ],
                "proper_models": [
                    {
                        "name": "xina_ct",
                        "central_bond_classes": ["CT", "XINA"],
                        "reference_quartet_classes": ["XICR", "XINA", "CT", "CO"],
                        "covered_canonical_classes": [
                            ["CO", "CT", "XINA", "XICR"],
                            ["CO", "CT", "XINA", "XICW"],
                        ],
                        "periodic_terms": [
                            {"phase_degrees": 10.0, "force_constant_kj_mol": 1.0, "multiplicity": 1},
                            {"phase_degrees": 20.0, "force_constant_kj_mol": 2.0, "multiplicity": 2},
                            {"phase_degrees": 30.0, "force_constant_kj_mol": 3.0, "multiplicity": 3},
                        ],
                    },
                    {
                        "name": "ct_co",
                        "central_bond_classes": ["CO", "CT"],
                        "reference_quartet_classes": ["XINA", "CT", "CO", "OH"],
                        "covered_canonical_classes": [
                            ["OH", "CO", "CT", "XINA"],
                            ["HC", "CT", "CO", "OH"],
                        ],
                        "periodic_terms": [
                            {"phase_degrees": 40.0, "force_constant_kj_mol": 4.0, "multiplicity": 1},
                            {"phase_degrees": 50.0, "force_constant_kj_mol": 5.0, "multiplicity": 2},
                            {"phase_degrees": 60.0, "force_constant_kj_mol": 6.0, "multiplicity": 3},
                        ],
                    },
                    {
                        "name": "co_oh",
                        "central_bond_classes": ["CO", "OH"],
                        "reference_quartet_classes": ["CT", "CO", "OH", "HO"],
                        "covered_canonical_classes": [["CT", "CO", "OH", "HO"]],
                        "periodic_terms": [
                            {"phase_degrees": 70.0, "force_constant_kj_mol": 7.0, "multiplicity": 1},
                            {"phase_degrees": 80.0, "force_constant_kj_mol": 8.0, "multiplicity": 2},
                            {"phase_degrees": 90.0, "force_constant_kj_mol": 9.0, "multiplicity": 3},
                        ],
                    },
                ],
                "global_proper_models": [
                    {
                        "name": "neutral_backbone",
                        "central_bond_classes": ["CT", "CT"],
                        "reference_quartet_classes": ["HC", "CT", "CT", "NA"],
                        "covered_canonical_classes": [["HC", "CT", "CT", "NA"]],
                        "periodic_terms": [
                            {"phase_degrees": 11.0, "force_constant_kj_mol": 1.1, "multiplicity": 1},
                            {"phase_degrees": 22.0, "force_constant_kj_mol": 2.2, "multiplicity": 2},
                            {"phase_degrees": 33.0, "force_constant_kj_mol": 3.3, "multiplicity": 3},
                        ],
                    }
                ],
                "pair_policy": "standard_opls_hoco_pair_retained",
            }
        ),
        encoding="utf-8",
    )
    return topology, ffnonbonded, insertion, spec


def test_install_replaces_only_covered_terms_and_preserves_pairs(tmp_path: Path) -> None:
    topology, ffnonbonded, insertion, spec = _write_fixture(tmp_path)
    audit = install_effective_central_bond_parameters(
        topology, ffnonbonded, insertion, spec, tmp_path / "audit.json"
    )
    assert audit["accepted"]
    assert audit["removed_angle_count"] == 1
    assert audit["removed_proper_count"] == 7
    assert audit["added_periodic_proper_count"] == 12
    assert audit["global_model_center_counts"] == {"neutral_backbone": 1}
    text = topology.read_text(encoding="utf-8")
    assert text.count(BEGIN_MARKER) == 1
    assert "8 4 5 3 3 0 0 0 0 0 0" in text
    assert "1 5 1" in text and "3 6 1" in text
    assert "1    3    4    5    9    10    1    1" in text


def test_install_global_model_without_special_endpoints(tmp_path: Path) -> None:
    topology, ffnonbonded, insertion, spec = _write_fixture(tmp_path)
    insertion.write_text(
        "polymer_atom_serial,linker_atom_serial" + chr(10), encoding="utf-8"
    )
    topology.write_text(
        topology.read_text(encoding="utf-8").replace(
            "[ system ]\nfixture\n[ molecules ]\nX 1\n",
            "; Include Position restraint file\n#ifdef POSRES\n#endif\n",
        ),
        encoding="utf-8",
    )
    payload = json.loads(spec.read_text(encoding="utf-8"))
    payload["angle_overrides"] = []
    payload["proper_models"] = []
    spec.write_text(json.dumps(payload), encoding="utf-8")

    audit = install_effective_central_bond_parameters(
        topology,
        ffnonbonded,
        insertion,
        spec,
        tmp_path / "audit.json",
        allow_empty_endpoints=True,
    )

    assert audit["accepted"] is True
    assert audit["endpoint_count"] == 0
    assert audit["global_model_center_counts"] == {"neutral_backbone": 1}
    assert audit["added_periodic_proper_count"] == 3
    assert topology.read_text(encoding="utf-8").index(BEGIN_MARKER) < topology.read_text(
        encoding="utf-8"
    ).index("#ifdef POSRES")


def test_junction_local_models_are_noop_without_special_endpoints(
    tmp_path: Path,
) -> None:
    topology, ffnonbonded, insertion, spec = _write_fixture(tmp_path)
    insertion.write_text("polymer_atom_serial,linker_atom_serial\\n", encoding="utf-8")
    payload = json.loads(spec.read_text(encoding="utf-8"))
    payload["global_proper_models"] = []
    spec.write_text(json.dumps(payload), encoding="utf-8")
    original = topology.read_bytes()

    audit = install_effective_central_bond_parameters(
        topology,
        ffnonbonded,
        insertion,
        spec,
        tmp_path / "audit.json",
        allow_empty_endpoints=True,
    )

    assert audit["accepted"] is True
    assert audit["applied"] is False
    assert audit["not_applicable"] is True
    assert audit["endpoint_count"] == 0
    assert audit["added_periodic_proper_count"] == 0
    assert audit["reason"] == (
        "junction_local_models_not_applicable_without_special_bond_endpoints"
    )
    assert topology.read_bytes() == original
    assert BEGIN_MARKER not in topology.read_text(encoding="utf-8")


def test_export_spec_uses_angle_class_from_fit_audit(tmp_path: Path) -> None:
    fit_path = tmp_path / "fit.json"
    angle_path = tmp_path / "angle.json"
    output_path = tmp_path / "spec.json"
    fit_path.write_text(
        json.dumps(
            {
                "accepted": True,
                "selected_iteration": 1,
                "model_policy": "independent_periodic_model_per_rotatable_central_bond",
                "pair_policy": "standard_opls_hoco_pair_retained",
                "reference_quartets_zero_based": {"xpyn_ct": [0, 1, 2, 3]},
                "selected_coefficients": {
                    "xpyn_ct": [
                        {
                            "phase_degrees": 0.0,
                            "force_constant_kj_mol": 1.0,
                            "multiplicity": 1,
                        }
                    ]
                },
                "fitted_topology_audit": {
                    "records": {
                        "propers": [
                            {
                                "atom_indices_zero_based": [0, 1, 2, 3],
                                "classes": "CA XPYN CT CO",
                                "status": "qm_fitted_effective_central_bond_periodic",
                            },
                            {
                                "atom_indices_zero_based": [4, 1, 2, 5],
                                "classes": "HC XPYN CT HC",
                                "status": "covered_by_effective_central_bond_model_no_direct_term",
                            },
                        ]
                    }
                },
            }
        ),
        encoding="utf-8",
    )
    angle_path.write_text(
        json.dumps(
            {
                "accepted": True,
                "expected_class_tuple": "CO CT XPYN",
                "equilibrium_angle_degrees": 113.0,
                "force_constant_kj_mol_rad2": 704.0,
            }
        ),
        encoding="utf-8",
    )

    spec = export_effective_parameter_spec(
        fit_path,
        angle_path,
        output_path,
        reference_terminal_atom_patterns={"xpyn_ct": "C*4"},
    )

    assert spec["angle_overrides"][0]["classes"] == ["CO", "CT", "XPYN"]
    assert spec["proper_models"][0]["reference_terminal_atom_pattern"] == "C*4"
