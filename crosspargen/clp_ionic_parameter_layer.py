from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


SOURCE_DOI = "10.1021/jp800281e"
SOURCE_URL = "https://doi.org/10.1021/jp800281e"
SOURCE_SI_DOI = "10.1021/jp800281e.s002"
SOURCE_SI_MD5 = "90416dc8e580172f043cc2335e6431ac"
PYRIDINIUM_SOURCE_DOI = "10.1021/jp063901o"
PYRIDINIUM_SOURCE_URL = "https://doi.org/10.1021/jp063901o"
CLP_REPOSITORY_URL = "https://github.com/paduagroup/clandp"
CLP_REPOSITORY_COMMIT = "3107c0d6158daf97c90ce418840b1b4874f5af98"


VENDORED_SOURCE_SHA256 = {
    "LICENSE": "352fc1e54d8517f8e3c6a3ae3ad3594f41f24d5bf73c84b4fb0a6574ea8ed6e9",
    "il.ff": "7c9aa507ad4eff45ed598c4fbbfcb4dd1960ed24a9857e7cf78b6bc3f93d7abf",
    "c4pyri.zmat": "4786ba4326a1549d6fce8876c4e94a14278456152a58d1bc92ea36796268a959",
    "bpycl_ff.itp": "bac46f6d6084ef3cea63094557fc0895487ce0980deb1cdb27abbe29b9baba18",
    "bpycl_bpy.itp": "e8d6677ff53a213faf39805dc5fa381cb258ce863ed70cafc6056a0dba8a51f6",
}


# Charges are source metadata only. Generated RTP charges remain CrossParGen RESP.
ATOM_TYPES: dict[str, dict[str, Any]] = {
    "xpoly_clp_na": {
        "class": "XINA", "element": "N", "atomic_number": 7,
        "mass": 14.007, "stock_charge": 0.15, "sigma_nm": 0.325,
        "epsilon_kj_mol": 0.71128,
        "description": "Both ring N atoms in dialkylimidazolium",
    },
    "xpoly_clp_cr": {
        "class": "XICR", "element": "C", "atomic_number": 6,
        "mass": 12.011, "stock_charge": -0.11, "sigma_nm": 0.355,
        "epsilon_kj_mol": 0.29288,
        "description": "C2 between the two N atoms in dialkylimidazolium",
    },
    "xpoly_clp_cw": {
        "class": "XICW", "element": "C", "atomic_number": 6,
        "mass": 12.011, "stock_charge": -0.13, "sigma_nm": 0.355,
        "epsilon_kj_mol": 0.29288,
        "description": "C4/C5 in dialkylimidazolium",
    },
    "xpoly_clp_so": {
        "class": "XSO", "element": "S", "atomic_number": 16,
        "mass": 32.066, "stock_charge": 1.18, "sigma_nm": 0.355,
        "epsilon_kj_mol": 1.046,
        "description": "S in alkylsulfonate R-SO3-",
    },
    "xpoly_clp_os3": {
        "class": "XOS3", "element": "O", "atomic_number": 8,
        "mass": 15.999, "stock_charge": -0.68, "sigma_nm": 0.315,
        "epsilon_kj_mol": 0.837,
        "description": "Resonance-equivalent O in alkylsulfonate R-SO3-",
    },
    "xpoly_clp_pyn": {
        "class": "XPYN", "element": "N", "atomic_number": 7,
        "mass": 14.007, "stock_charge": 0.15, "sigma_nm": 0.325,
        "epsilon_kj_mol": 0.71128,
        "description": "N-substituted pyridinium ring N from CL&P III",
        "source_doi": PYRIDINIUM_SOURCE_DOI,
    },
    "xpoly_clp_pyca": {
        "class": "CA", "element": "C", "atomic_number": 6,
        "mass": 12.011, "stock_charge": 0.0, "sigma_nm": 0.355,
        "epsilon_kj_mol": 0.29288,
        "description": "Pyridinium ring C from CL&P III; positional stock q omitted",
        "source_doi": PYRIDINIUM_SOURCE_DOI,
    },
    "xpoly_clp_pyha": {
        "class": "HA", "element": "H", "atomic_number": 1,
        "mass": 1.008, "stock_charge": 0.15, "sigma_nm": 0.242,
        "epsilon_kj_mol": 0.12552,
        "description": "Pyridinium ring H from CL&P III",
        "source_doi": PYRIDINIUM_SOURCE_DOI,
    },
}


# Source bond force constants are kJ mol-1 A-2 and are multiplied by 100.
BONDS = [
    ("XICR", "HA", 0.1080, 284500.0, "CR-HA; SI rigid marker represented harmonically"),
    ("XICW", "HA", 0.1080, 284500.0, "CW-HA; SI rigid marker represented harmonically"),
    ("XICR", "XINA", 0.1315, 399200.0, "CR-NA"),
    ("XICW", "XINA", 0.1378, 357400.0, "CW-NA"),
    ("XICW", "XICW", 0.1341, 435200.0, "CW-CW"),
    ("XINA", "CT", 0.1466, 282000.0, "NA-CT"),
    ("CT", "XSO", 0.1792, 197000.0, "CT-SO alkylsulfonate"),
    ("XOS3", "XSO", 0.1455, 533100.0, "OS3-SO alkylsulfonate"),
    ("CA", "XPYN", 0.1340, 404200.0, "CA-NA pyridinium; CL&P III"),
    ("XPYN", "CT", 0.1466, 282000.0, "NA-CT pyridinium substituent; CL&P III"),
]


ANGLES = [
    ("XICW", "XINA", "XICR", 108.0, 585.8, "CW-NA-CR"),
    ("XICW", "XINA", "CT", 125.6, 585.8, "CW-NA-CT"),
    ("XICR", "XINA", "CT", 126.4, 585.8, "CR-NA-CT"),
    ("XINA", "XICR", "HA", 125.1, 292.9, "NA-CR-HA"),
    ("XINA", "XICR", "XINA", 109.8, 585.8, "NA-CR-NA"),
    ("XINA", "XICW", "XICW", 107.1, 585.8, "NA-CW-CW"),
    ("XINA", "XICW", "HA", 122.0, 292.9, "NA-CW-HA"),
    ("XICW", "XICW", "HA", 130.9, 292.9, "CW-CW-HA"),
    ("XINA", "CT", "HC", 110.7, 313.8, "NA-CT-HC"),
    ("XINA", "CT", "CT", 112.7, 488.3, "NA-CT-CT"),
    ("CT", "XSO", "XOS3", 104.4, 870.0, "CT-SO-OS3"),
    ("CT", "CT", "XSO", 113.3, 582.97, "CT-CT-SO"),
    ("HC", "CT", "XSO", 107.3, 390.25, "HC-CT-SO"),
    ("XOS3", "XSO", "XOS3", 114.0, 969.0, "OS3-SO-OS3"),
    ("CA", "XPYN", "CA", 120.4, 585.8, "CA-NA-CA pyridinium; CL&P III"),
    ("CA", "XPYN", "CT", 119.8, 585.8, "CA-NA-CT pyridinium; CL&P III"),
    ("CA", "CA", "XPYN", 120.0, 585.8, "CA-CA-NA pyridinium; CL&P III"),
    ("XPYN", "CA", "HA", 120.0, 292.9, "NA-CA-HA pyridinium; CL&P III"),
    ("XPYN", "CT", "HC", 109.5, 292.9, "NA-CT-HC pyridinium; CL&P III"),
    ("XPYN", "CT", "CT", 112.7, 488.3, "NA-CT-CT pyridinium; CL&P III"),
]


# OPLS Fourier coefficients F1..F4 in kJ/mol from the SI.
FOURIER_DIHEDRALS = [
    ("XICW", "XINA", "XICR", "XINA", 0.0, 19.4600, 0.0, 0.0),
    ("XICW", "XINA", "XICR", "HA", 0.0, 19.4600, 0.0, 0.0),
    ("CT", "XINA", "XICR", "XINA", 0.0, 19.4600, 0.0, 0.0),
    ("CT", "XINA", "XICR", "HA", 0.0, 19.4600, 0.0, 0.0),
    ("XICR", "XINA", "XICW", "XICW", 0.0, 12.5500, 0.0, 0.0),
    ("XICR", "XINA", "XICW", "HA", 0.0, 12.5500, 0.0, 0.0),
    ("CT", "XINA", "XICW", "XICW", 0.0, 12.5500, 0.0, 0.0),
    ("CT", "XINA", "XICW", "HA", 0.0, 12.5500, 0.0, 0.0),
    ("XINA", "XICW", "XICW", "XINA", 0.0, 44.9800, 0.0, 0.0),
    ("XINA", "XICW", "XICW", "HA", 0.0, 44.9800, 0.0, 0.0),
    ("HA", "XICW", "XICW", "HA", 0.0, 44.9800, 0.0, 0.0),
    ("XICW", "XINA", "CT", "HC", 0.0, 0.0, 0.5190, 0.0),
    ("XICR", "XINA", "CT", "HC", 0.0, 0.0, 0.0, 0.0),
    ("XICW", "XINA", "CT", "CT", -7.1535, 6.1064, 0.7939, 0.0),
    ("XICR", "XINA", "CT", "CT", -5.2691, 0.0, 0.0, 0.0),
    ("XINA", "CT", "CT", "CT", -7.4797, 3.1642, -1.2026, 0.0),
    ("XINA", "CT", "CT", "HC", 0.0, 0.0, 0.3670, 0.0),
    ("CT", "CT", "XSO", "XOS3", 0.0, 0.0, 1.3938, 0.0),
    ("CT", "CT", "CT", "XSO", -16.1000, -2.0046, 0.7674, 0.0),
    ("HC", "CT", "CT", "XSO", 0.0, 0.0, 1.3797, 0.0),
    ("HC", "CT", "XSO", "XOS3", 0.0, 0.0, 1.6250, 0.0),
    ("XPYN", "CA", "CA", "CA", 0.0, 30.3340, 0.0, 0.0),
    ("XPYN", "CA", "CA", "HA", 0.0, 30.3340, 0.0, 0.0),
    ("CA", "XPYN", "CA", "CA", 0.0, 12.5520, 0.0, 0.0),
    ("CA", "XPYN", "CA", "HA", 0.0, 12.5520, 0.0, 0.0),
    ("CT", "XPYN", "CA", "CA", 0.0, 12.5520, 0.0, 0.0),
    ("CT", "XPYN", "CA", "HA", 0.0, 12.5520, 0.0, 0.0),
    ("CA", "XPYN", "CT", "HC", 0.0, 0.0, 0.0, 0.0),
    ("CA", "XPYN", "CT", "CT", 0.0, 1.0920, 0.0, 0.7930),
    # The CL&P III source uses NA for the N-substituted pyridinium N. XPYN is
    # CrossParGen's distinct bonded class for that same atom, avoiding collisions
    # with the imidazolium NA class while retaining the source parameters.
    ("XPYN", "CT", "CT", "CT", -7.4797, 3.1642, -1.2026, 0.0),
    ("XPYN", "CT", "CT", "HC", 0.0, 0.0, 0.3670, 0.0),
]


# CL&P III/GROMACS uses OPLS function 5 for these explicit out-of-plane terms.
PYRIDINIUM_IMPROPER_FOURIER = [
    ("CA", "CA", "XPYN", "CT", 0.0, 9.2048, 0.0, 0.0),
    ("CA", "XPYN", "CA", "HA", 0.0, 9.2048, 0.0, 0.0),
]


def opls_fourier_to_rb(
    f1: float, f2: float, f3: float, f4: float
) -> tuple[float, float, float, float, float, float]:
    """Convert OPLS F1..F4 to GROMACS Ryckaert-Bellemans C0..C5."""
    return (
        f2 + 0.5 * (f1 + f3),
        0.5 * (-f1 + 3.0 * f3),
        -f2 + 4.0 * f4,
        -2.0 * f3,
        -4.0 * f4,
        0.0,
    )


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_vendored_clp_sources() -> dict[str, Any]:
    source_dir = Path(__file__).resolve().parent / "data" / "clp_pyridinium"
    rows = []
    for name, expected in VENDORED_SOURCE_SHA256.items():
        path = source_dir / name
        actual = _sha256(path) if path.exists() else None
        rows.append(
            {
                "file": name,
                "path": str(path),
                "expected_sha256": expected,
                "actual_sha256": actual,
                "accepted": actual == expected,
            }
        )
    return {
        "repository": CLP_REPOSITORY_URL,
        "repository_commit": CLP_REPOSITORY_COMMIT,
        "files": rows,
        "accepted": bool(rows) and all(row["accepted"] for row in rows),
    }


def state_specific_type_remap(row: dict[str, Any]) -> dict[str, str] | None:
    """Return the audited external type for one graph-annotated atom, if any."""
    remap = {
        "opls_557": "xpoly_clp_na",
        "opls_559": "xpoly_clp_na",
        "opls_558": "xpoly_clp_cr",
        "opls_560": "xpoly_clp_cw",
        "opls_561": "xpoly_clp_cw",
    }
    old_type = str(row.get("atom_type", ""))
    positive_ring = str(
        row.get("positive_aromatic_ring_context", "False")
    ).lower() in {"1", "true", "yes"}
    new_type: str | None = None
    environment = ""
    element = str(row.get("element", ""))
    formal_charge = int(float(row.get("formal_charge") or 0))
    ring_sizes = {
        value.strip()
        for value in str(row.get("positive_aromatic_ring_sizes", "")).split(",")
        if value.strip()
    }
    ring_nitrogen_counts = {
        value.strip()
        for value in str(
            row.get("positive_aromatic_ring_nitrogen_counts", "")
        ).split(",")
        if value.strip()
    }
    pyridinium_context = (
        positive_ring
        and ring_sizes == {"6"}
        and ring_nitrogen_counts == {"1"}
    )
    if pyridinium_context and element == "N" and formal_charge > 0:
        new_type = "xpoly_clp_pyn"
        environment = "n_substituted_pyridinium_ring"
    elif pyridinium_context and element == "C":
        new_type = "xpoly_clp_pyca"
        environment = "n_substituted_pyridinium_ring"
    elif pyridinium_context and element == "H":
        new_type = "xpoly_clp_pyha"
        environment = "n_substituted_pyridinium_ring"
    elif positive_ring and old_type in remap:
        new_type = remap[old_type]
        environment = "positively_charged_dialkylimidazolium_ring"
    elif old_type == "opls_474":
        new_type = "xpoly_clp_so"
        environment = "tethered_alkylsulfonate_sulfur"
    elif old_type == "opls_475":
        new_type = "xpoly_clp_os3"
        environment = "tethered_alkylsulfonate_oxygen"
    if new_type is None:
        return None
    return {
        "atom_type": new_type,
        "environment": environment,
        "assignment_origin": "clp_ionic_2008_state_specific_parameter_layer",
        "source_doi": str(ATOM_TYPES[new_type].get("source_doi", SOURCE_DOI)),
    }


def apply_state_specific_type_remap(
    projected_rows: list[dict[str, Any]], package_dir: Path
) -> dict[str, Any]:
    """Replace only audited ionic states after Foyer's native identity pass."""
    records: list[dict[str, Any]] = []
    for row in projected_rows:
        old_type = str(row.get("atom_type", ""))
        assignment = state_specific_type_remap(row)
        if assignment is None:
            row.setdefault("atom_type_assignment_origin", "foyer_native_oplsaa")
            continue
        new_type = assignment["atom_type"]
        row["pre_parameter_layer_atom_type"] = old_type
        row["atom_type"] = new_type
        row["atom_type_assignment_origin"] = assignment["assignment_origin"]
        records.append(
            {
                "target_state": row.get("target_state", ""),
                "rtp_atom_name": row.get("rtp_atom_name", ""),
                "element": row.get("element", ""),
                "formal_charge": row.get("formal_charge", ""),
                "environment": assignment["environment"],
                "foyer_native_type": old_type,
                "assigned_type": new_type,
                "assigned_class": ATOM_TYPES[new_type]["class"],
                "source_doi": assignment["source_doi"],
            }
        )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "clp_ionic_state_specific_atom_type_remap",
        "parameter_family": "CL&P OPLS-derived ionic-liquid force field",
        "source_doi": SOURCE_DOI,
        "source_si_doi": SOURCE_SI_DOI,
        "source_si_expected_md5": SOURCE_SI_MD5,
        "pyridinium_source_doi": PYRIDINIUM_SOURCE_DOI,
        "official_repository": CLP_REPOSITORY_URL,
        "official_repository_commit": CLP_REPOSITORY_COMMIT,
        "policy": (
            "Foyer provides the native OPLS chemical identity first. Only atoms "
            "proven by the molecular graph to belong to a charged "
            "dialkylimidazolium ring, N-substituted pyridinium ring, or R-SO3- "
            "group are remapped to distinct external types; neutral imidazole "
            "and neutral pyridine remain unchanged."
        ),
        "assignment_count": len(records),
        "assignments": records,
        "active_external_atom_types": sorted(
            {record["assigned_type"] for record in records}
        ),
        "accepted": bool(records),
    }
    write_json(package_dir / "clp_ionic_parameter_layer_typing_audit.json", audit)
    return audit


def external_type_registry() -> dict[str, dict[str, Any]]:
    return {
        name: {
            **values,
            "smarts": "state-specific graph remap after Foyer native typing",
            "doi": values.get("source_doi", SOURCE_DOI),
            "assignment_origin": "external_validated_parameter_layer",
        }
        for name, values in ATOM_TYPES.items()
    }


def install_gromacs_parameter_layer(
    ff_dir: Path, generated_root: Path, active_types: set[str]
) -> dict[str, Any]:
    selected = sorted(active_types & set(ATOM_TYPES))
    source_verification = verify_vendored_clp_sources()
    audit_path = generated_root / "clp_ionic_parameter_layer_audit.json"
    if not selected:
        audit = {
            "created_at": utc_timestamp(), "phase": "clp_ionic_parameter_layer",
            "applied": False, "active_external_atom_types": [],
            "vendored_source_verification": source_verification,
            "accepted": source_verification["accepted"],
        }
        write_json(audit_path, audit)
        return audit

    atp = ff_dir / "atomtypes.atp"
    nonbonded = ff_dir / "ffnonbonded.itp"
    bonded = ff_dir / "ffbonded.itp"
    before = {path.name: _sha256(path) for path in (atp, nonbonded, bonded)}
    active_custom_classes = {
        str(ATOM_TYPES[name]["class"])
        for name in selected
        if str(ATOM_TYPES[name]["class"]).startswith("X")
    }

    def interaction_is_active(classes: tuple[str, ...]) -> bool:
        required_custom = {value for value in classes if value.startswith("X")}
        return bool(required_custom) and required_custom <= active_custom_classes

    selected_bonds = [
        row for row in BONDS if interaction_is_active(tuple(row[:2]))
    ]
    selected_angles = [
        row for row in ANGLES if interaction_is_active(tuple(row[:3]))
    ]
    selected_dihedrals = [
        row for row in FOURIER_DIHEDRALS if interaction_is_active(tuple(row[:4]))
    ]

    atp_lines = [
        f"{name:<18s} {ATOM_TYPES[name]['mass']:10.5f}  ; "
        f"{ATOM_TYPES[name]['description']}; {SOURCE_DOI}"
        for name in selected
    ]
    atp.write_text(
        atp.read_text(encoding="utf-8")
        + "\n; CrossParGen CL&P ionic parameter layer\n"
        + "\n".join(atp_lines) + "\n",
        encoding="utf-8",
    )
    nb_lines = []
    for name in selected:
        row = ATOM_TYPES[name]
        nb_lines.append(
            f"{name:<18s} {row['class']:<6s} {row['atomic_number']:2d} "
            f"{row['mass']:10.5f} {row['stock_charge']:9.5f} A "
            f"{row['sigma_nm']:.8e} {row['epsilon_kj_mol']:.8e}"
        )
    nonbonded.write_text(
        nonbonded.read_text(encoding="utf-8")
        + "\n; CrossParGen CL&P ionic parameter layer; RTP RESP charges supersede stock q\n"
        + "\n".join(nb_lines) + "\n",
        encoding="utf-8",
    )

    bond_lines = [
        f"{a:<6s} {b:<6s} 1 {r0:10.6f} {k:12.4f} ; {label}"
        for a, b, r0, k, label in selected_bonds
    ]
    angle_lines = [
        f"{a:<6s} {b:<6s} {c:<6s} 1 {theta:10.4f} {k:12.4f} ; {label}"
        for a, b, c, theta, k, label in selected_angles
    ]
    dihedral_lines = []
    for a, b, c, d, f1, f2, f3, f4 in selected_dihedrals:
        coeffs = opls_fourier_to_rb(f1, f2, f3, f4)
        dihedral_lines.append(
            f"{a:<6s} {b:<6s} {c:<6s} {d:<6s} 3 "
            + " ".join(f"{value:11.5f}" for value in coeffs)
            + f" ; OPLS F=({f1},{f2},{f3},{f4})"
        )
    bonded.write_text(
        bonded.read_text(encoding="utf-8")
        + f"\n; CrossParGen CL&P ionic parameter layer; DOI {SOURCE_DOI}; "
        + f"pyridinium DOI {PYRIDINIUM_SOURCE_DOI}\n"
        + "[ bondtypes ]\n" + "\n".join(bond_lines)
        + "\n[ angletypes ]\n" + "\n".join(angle_lines)
        + "\n[ dihedraltypes ]\n" + "\n".join(dihedral_lines) + "\n",
        encoding="utf-8",
    )
    after = {path.name: _sha256(path) for path in (atp, nonbonded, bonded)}
    audit = {
        "created_at": utc_timestamp(),
        "phase": "clp_ionic_parameter_layer",
        "applied": True,
        "source_doi": SOURCE_DOI,
        "source_url": SOURCE_URL,
        "source_si_doi": SOURCE_SI_DOI,
        "source_si_expected_md5": SOURCE_SI_MD5,
        "pyridinium_source_doi": PYRIDINIUM_SOURCE_DOI,
        "pyridinium_source_url": PYRIDINIUM_SOURCE_URL,
        "pyridinium_bonded_parameter_policy": (
            "Pyridinium-local bonded terms are retained from CL&P III. The "
            "XPYN-CT-CT-CT and XPYN-CT-CT-HC terms are documented analogue "
            "transfers from the CL&P database, supported by their use in the "
            "official N-butylpyridinium topology; no provisional overlay."
        ),
        "official_repository": CLP_REPOSITORY_URL,
        "official_repository_commit": CLP_REPOSITORY_COMMIT,
        "vendored_source_verification": source_verification,
        "active_external_atom_types": selected,
        "atom_type_rows_added": len(selected),
        "active_custom_bonded_classes": sorted(active_custom_classes),
        "bond_rows_added": len(selected_bonds),
        "angle_rows_added": len(selected_angles),
        "dihedral_rows_added": len(selected_dihedrals),
        "pyridinium_improper_rows_added": 0,
        "pyridinium_improper_policy": (
            "CrossParGen graph-generated improper_Z_CA_X_Y assignments are retained. "
            "Its 180-degree, 4.6024 kJ/mol, multiplicity-2 periodic term is "
            "energy-equivalent to the CL&P III OPLS F2=9.2048 kJ/mol "
            "out-of-plane term. Improper class rows are not inserted as generic "
            "proper dihedraltypes."
        ),
        "charge_policy": "CrossParGen RESP charges in RTP supersede source stock charges",
        "unit_conversions": {
            "sigma": "A / 10 -> nm",
            "bond_length": "A / 10 -> nm",
            "bond_force_constant": "kJ mol-1 A-2 * 100 -> kJ mol-1 nm-2",
            "angle": "degree and kJ mol-1 rad-2 unchanged",
            "dihedral": "OPLS F1..F4 converted exactly to GROMACS RB C0..C5",
        },
        "source_rigid_bond_handling": (
            "The SI marks aromatic C-H bonds as rigid with negative constants; "
            "the magnitude is represented as a positive harmonic constant so "
            "unconstrained GROMACS EM remains defined."
        ),
        "file_sha256_before": before,
        "file_sha256_after": after,
        "opls_gromacs_compatibility": {
            "nbfunc": 1,
            "combination_rule": 3,
            "generate_pairs": "yes",
            "fudge_lj": 0.5,
            "fudge_qq": 0.5,
            "official_clp_gromacs_defaults_match_oplsaa": True,
        },
        "accepted": source_verification["accepted"],
    }
    write_json(audit_path, audit)
    return audit
