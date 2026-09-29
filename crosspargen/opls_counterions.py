from __future__ import annotations

from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


BOSS51_CHLORIDE = {
    "atom_type": "LP_BOSS51_CL",
    "mass": 35.453,
    "charge": -1.0,
    "sigma_nm": 0.402,
    "epsilon_kj_mol": 2.97064,
    "source": "BOSS 5.1 oplsaa.par active atom-type record 401",
    "source_record": "401 17 Cl -1.0 4.02 0.71 Cl-",
    "unit_conversion": "sigma A/10; epsilon kcal/mol*4.184",
}


def ensure_boss51_chloride_forcefield(
    forcefield_dir: Path,
    *,
    audit_path: Path | None = None,
) -> dict[str, Any]:
    """Install the current BOSS 5.1 chloride record in an academic OPLS FF."""

    forcefield_dir = forcefield_dir.resolve()
    nonbonded_path = forcefield_dir / "ffnonbonded.itp"
    atp_path = forcefield_dir / "atomtypes.atp"
    ions_path = forcefield_dir / "ions.itp"
    if not nonbonded_path.is_file() or not atp_path.is_file():
        raise FileNotFoundError(
            f"Academic OPLS force field is incomplete: {forcefield_dir}"
        )

    atom_type = str(BOSS51_CHLORIDE["atom_type"])
    nonbonded = nonbonded_path.read_text(encoding="ascii")
    matching = [
        raw.split(";", 1)[0].split()
        for raw in nonbonded.splitlines()
        if raw.split(";", 1)[0].split()[:1] == [atom_type]
    ]
    expected = (
        float(BOSS51_CHLORIDE["mass"]),
        float(BOSS51_CHLORIDE["sigma_nm"]),
        float(BOSS51_CHLORIDE["epsilon_kj_mol"]),
    )
    if matching:
        if len(matching) != 1 or len(matching[0]) < 7:
            raise ValueError(f"Malformed or duplicate {atom_type} atomtype rows")
        observed = (
            float(matching[0][2]),
            float(matching[0][5]),
            float(matching[0][6]),
        )
        if any(abs(left - right) > 1.0e-8 for left, right in zip(observed, expected)):
            raise ValueError(
                f"Existing {atom_type} values {observed} conflict with BOSS 5.1 "
                f"record 401 {expected}"
            )
        atomtype_added = False
    else:
        line = (
            f"{atom_type:<18s} {atom_type:<18s} "
            f"{float(BOSS51_CHLORIDE['mass']):10.5f} 0.00000 A "
            f"{float(BOSS51_CHLORIDE['sigma_nm']):14.8e} "
            f"{float(BOSS51_CHLORIDE['epsilon_kj_mol']):14.8e}"
        )
        nonbonded_path.write_text(nonbonded.rstrip() + "\n" + line + "\n", encoding="ascii")
        atomtype_added = True

    atp = atp_path.read_text(encoding="ascii")
    if not any(raw.split()[:1] == [atom_type] for raw in atp.splitlines()):
        atp_path.write_text(
            atp.rstrip()
            + "\n"
            + f"{atom_type:<18s} {float(BOSS51_CHLORIDE['mass']):10.5f}\n",
            encoding="ascii",
        )

    expected_ions = (
        "[ moleculetype ]\n"
        "; molname nrexcl\n"
        "CL 1\n\n"
        "[ atoms ]\n"
        "; id type resnr residue atom cgnr charge mass\n"
        f"1 {atom_type} 1 CL CL 1 -1.00000000 "
        f"{float(BOSS51_CHLORIDE['mass']):.5f}\n"
    )
    ions_added = not ions_path.is_file()
    if ions_added:
        ions_path.write_text(expected_ions, encoding="ascii")
    elif ions_path.read_text(encoding="ascii") != expected_ions:
        raise ValueError(
            f"Existing ions.itp conflicts with the audited BOSS 5.1 chloride model: {ions_path}"
        )

    audit = {
        "created_at": utc_timestamp(),
        "accepted": True,
        "forcefield_dir": str(forcefield_dir),
        "atom_type": atom_type,
        "mass": BOSS51_CHLORIDE["mass"],
        "charge": BOSS51_CHLORIDE["charge"],
        "sigma_nm": BOSS51_CHLORIDE["sigma_nm"],
        "epsilon_kj_mol": BOSS51_CHLORIDE["epsilon_kj_mol"],
        "parameter_source": BOSS51_CHLORIDE["source"],
        "source_record": BOSS51_CHLORIDE["source_record"],
        "unit_conversion": BOSS51_CHLORIDE["unit_conversion"],
        "atomtype_added": atomtype_added,
        "ions_itp_added": ions_added,
        "ions_itp": str(ions_path),
    }
    if audit_path is not None:
        write_json(audit_path, audit)
    return audit
