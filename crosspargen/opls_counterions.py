from __future__ import annotations

from pathlib import Path
from typing import Any

from .audit import utc_timestamp, write_json


BOSS51_COUNTERIONS: dict[str, dict[str, Any]] = {
    "CL": {
        "atom_type": "LP_BOSS51_CL",
        "mass": 35.453,
        "charge": -1.0,
        "sigma_nm": 0.402,
        "epsilon_kj_mol": 2.97064,
        "source": "BOSS 5.1 oplsaa.par active atom-type record 401",
        "source_record": "401 17 Cl -1.0 4.02 0.71 Cl-",
        "unit_conversion": "sigma A/10; epsilon kcal/mol*4.184",
    },
    "BR": {
        "atom_type": "LP_BOSS51_BR",
        "mass": 79.904,
        "charge": -1.0,
        "sigma_nm": 0.428,
        "epsilon_kj_mol": 2.97064,
        "source": "BOSS 5.1 oplsaa.par active atom-type record 402",
        "source_record": "402 35 Br -1.0 4.28 0.71 Br-",
        "unit_conversion": "sigma A/10; epsilon kcal/mol*4.184",
    },
}

# Compatibility export for callers that inspected the original constant.
BOSS51_CHLORIDE = BOSS51_COUNTERIONS["CL"]


def normalize_counterion_species(species: str) -> str:
    normalized = str(species).strip().upper()
    if normalized not in BOSS51_COUNTERIONS:
        supported = ", ".join(sorted(BOSS51_COUNTERIONS))
        raise ValueError(
            f"Unsupported BOSS 5.1 counterion {species!r}; supported: {supported}"
        )
    return normalized


def boss51_counterion_model(species: str) -> dict[str, Any]:
    normalized = normalize_counterion_species(species)
    return {"species": normalized, **BOSS51_COUNTERIONS[normalized]}


def ensure_boss51_counterion_forcefield(
    forcefield_dir: Path,
    *,
    species: str,
    audit_path: Path | None = None,
) -> dict[str, Any]:
    """Install one audited BOSS 5.1 monatomic counterion in an OPLS FF."""

    counterion = boss51_counterion_model(species)
    species = str(counterion["species"])


    forcefield_dir = forcefield_dir.resolve()
    nonbonded_path = forcefield_dir / "ffnonbonded.itp"
    atp_path = forcefield_dir / "atomtypes.atp"
    ions_path = forcefield_dir / "ions.itp"
    if not nonbonded_path.is_file() or not atp_path.is_file():
        raise FileNotFoundError(
            f"Academic OPLS force field is incomplete: {forcefield_dir}"
        )

    atom_type = str(counterion["atom_type"])
    nonbonded = nonbonded_path.read_text(encoding="ascii")
    matching = [
        raw.split(";", 1)[0].split()
        for raw in nonbonded.splitlines()
        if raw.split(";", 1)[0].split()[:1] == [atom_type]
    ]
    expected = (
        float(counterion["mass"]),
        float(counterion["sigma_nm"]),
        float(counterion["epsilon_kj_mol"]),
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
                f"record {counterion['source_record'].split()[0]} {expected}"
            )
        atomtype_added = False
    else:
        line = (
            f"{atom_type:<18s} {atom_type:<18s} "
            f"{float(counterion['mass']):10.5f} 0.00000 A "
            f"{float(counterion['sigma_nm']):14.8e} "
            f"{float(counterion['epsilon_kj_mol']):14.8e}"
        )
        nonbonded_path.write_text(nonbonded.rstrip() + "\n" + line + "\n", encoding="ascii")
        atomtype_added = True

    atp = atp_path.read_text(encoding="ascii")
    if not any(raw.split()[:1] == [atom_type] for raw in atp.splitlines()):
        atp_path.write_text(
            atp.rstrip()
            + "\n"
            + f"{atom_type:<18s} {float(counterion['mass']):10.5f}\n",
            encoding="ascii",
        )

    expected_ions = (
        "[ moleculetype ]\n"
        "; molname nrexcl\n"
        f"{species} 1\n\n"
        "[ atoms ]\n"
        "; id type resnr residue atom cgnr charge mass\n"
        f"1 {atom_type} 1 {species} {species} 1 "
        f"{float(counterion['charge']):.8f} {float(counterion['mass']):.5f}\n"
    )
    ions_added = not ions_path.is_file()
    if ions_added:
        ions_path.write_text(expected_ions, encoding="ascii")
    elif ions_path.read_text(encoding="ascii") != expected_ions:
        raise ValueError(
            "Existing ions.itp conflicts with the audited BOSS 5.1 "
            f"{species} model: {ions_path}"
        )

    audit = {
        "created_at": utc_timestamp(),
        "accepted": True,
        "forcefield_dir": str(forcefield_dir),
        "counterion_species": species,
        "atom_type": atom_type,
        "mass": counterion["mass"],
        "charge": counterion["charge"],
        "sigma_nm": counterion["sigma_nm"],
        "epsilon_kj_mol": counterion["epsilon_kj_mol"],
        "parameter_source": counterion["source"],
        "source_record": counterion["source_record"],
        "unit_conversion": counterion["unit_conversion"],
        "atomtype_added": atomtype_added,
        "ions_itp_added": ions_added,
        "ions_itp": str(ions_path),
    }
    if audit_path is not None:
        write_json(audit_path, audit)
    return audit


def ensure_boss51_chloride_forcefield(
    forcefield_dir: Path,
    *,
    audit_path: Path | None = None,
) -> dict[str, Any]:
    """Compatibility wrapper for the historical chloride-only API."""

    return ensure_boss51_counterion_forcefield(
        forcefield_dir,
        species="CL",
        audit_path=audit_path,
    )
