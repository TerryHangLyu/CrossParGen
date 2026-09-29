from __future__ import annotations

import hashlib
import re
from pathlib import Path
from typing import Any, Iterable

from .audit import utc_timestamp, write_json
from .gromacs_topology_bundle import materialize_topology_bundle


GROMACS_DRY2D_WALL_POLICY_VERSION = "crosspargen_gromacs_dry2d_wall_v1"
GROMACS_WALL_ATOMTYPE = "W"
GROMACS_WALL_OVERLAY_FILENAME = "crosspargen_wall_atomtypes.itp"
LEGACY_GROMACS_WALL_OVERLAY_FILENAMES = ("xpoly_wall_atomtypes.itp",)

# These are the established GROMACS dry-film wall parameters used by the
# validated pre-CrossParGen make_dry workflow.  They are deliberately distinct
# from the temporary LAMMPS WCA cleanup wall.
GROMACS_WALL_BOND_TYPE = "W"
GROMACS_WALL_MASS_DA = 0.0
GROMACS_WALL_CHARGE_E = 0.0
GROMACS_WALL_PARTICLE_TYPE = "A"
GROMACS_WALL_SIGMA_NM = 0.3190
GROMACS_WALL_EPSILON_KJ_MOL = 0.6500
GROMACS_WALL_PARAMETER_SOURCE = (
    "validated legacy make_dry GROMACS 12-6 wall definition retained unchanged"
)
GROMACS_FORCEFIELD_INCLUDE_REBIND_POLICY_VERSION = (
    "crosspargen_gromacs_forcefield_include_rebind_v1"
)
LEGACY_GROMACS_FORCEFIELD_DIRECTORY_NAMES = ("10Q5.ff",)

_INCLUDE_RE = re.compile(r'^\s*#\s*include\s+["<]([^">]+)[">]')
_SECTION_RE = re.compile(r"^\s*\[\s*([^]]+)\s*]\s*(?:;.*)?$")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def gromacs_wall_parameter_payload() -> dict[str, Any]:
    return {
        "policy_version": GROMACS_DRY2D_WALL_POLICY_VERSION,
        "atomtype": GROMACS_WALL_ATOMTYPE,
        "bond_type": GROMACS_WALL_BOND_TYPE,
        "mass_Da": GROMACS_WALL_MASS_DA,
        "charge_e": GROMACS_WALL_CHARGE_E,
        "particle_type": GROMACS_WALL_PARTICLE_TYPE,
        "sigma_nm": GROMACS_WALL_SIGMA_NM,
        "epsilon_kJ_mol": GROMACS_WALL_EPSILON_KJ_MOL,
        "parameter_source": GROMACS_WALL_PARAMETER_SOURCE,
        "semantics": "GROMACS 12-6 wall pseudo atom type; never assigned to molecular atoms",
        "distinct_from_lammps_cleanup_wall": True,
    }


def _overlay_text() -> str:
    return (
        "; CrossParGen dry-2D GROMACS boundary pseudo atom type\n"
        "; This is not assigned to molecular atoms and is not the LAMMPS WCA wall.\n"
        "[ atomtypes ]\n"
        "; name  bond_type  mass  charge  ptype  sigma(nm)  epsilon(kJ/mol)\n"
        f"{GROMACS_WALL_ATOMTYPE:<7} {GROMACS_WALL_BOND_TYPE:<10} "
        f"{GROMACS_WALL_MASS_DA:.1f}   {GROMACS_WALL_CHARGE_E:.1f}     "
        f"{GROMACS_WALL_PARTICLE_TYPE}      {GROMACS_WALL_SIGMA_NM:.4f}     "
        f"{GROMACS_WALL_EPSILON_KJ_MOL:.4f}\n"
    )


def _resolve_include(parent: Path, include: str) -> Path:
    candidate = Path(include)
    return candidate.resolve() if candidate.is_absolute() else (parent / candidate).resolve()


def _collect_includes(
    topology: Path,
    *,
    visited: set[Path] | None = None,
) -> tuple[list[Path], list[dict[str, str]]]:
    topology = topology.resolve()
    visited = set() if visited is None else visited
    if topology in visited:
        return [], []
    visited.add(topology)
    files = [topology]
    missing: list[dict[str, str]] = []
    if not topology.is_file():
        return files, [{"included_from": str(topology), "include": "<root>"}]
    for raw in topology.read_text(encoding="utf-8", errors="ignore").splitlines():
        match = _INCLUDE_RE.match(raw)
        if not match:
            continue
        include = match.group(1)
        child = _resolve_include(topology.parent, include)
        if not child.is_file():
            missing.append({"included_from": str(topology), "include": include})
            continue
        child_files, child_missing = _collect_includes(child, visited=visited)
        files.extend(child_files)
        missing.extend(child_missing)
    return files, missing


def rebind_managed_forcefield_include(
    topology: Path,
    forcefield_dir: Path,
    *,
    audit_path: Path | None = None,
) -> dict[str, Any]:
    """Replace a stale absolute force-field include with its package-relative path."""

    topology = topology.resolve()
    forcefield_dir = forcefield_dir.resolve()
    expected = forcefield_dir / "forcefield.itp"
    if not topology.is_file():
        raise FileNotFoundError(topology)
    if not expected.is_file():
        raise FileNotFoundError(expected)

    lines = topology.read_text(encoding="utf-8", errors="ignore").splitlines(True)
    candidates: list[tuple[int, str, re.Match[str]]] = []
    for line_number, raw in enumerate(lines, start=1):
        match = _INCLUDE_RE.match(raw)
        if not match:
            continue
        include = match.group(1)
        include_path = Path(include)
        if include_path.name == "forcefield.itp" and include_path.parent.name.endswith(
            ".ff"
        ):
            candidates.append((line_number, raw, match))
    if len(candidates) != 1:
        raise RuntimeError(
            "managed_gromacs_forcefield_include_count_mismatch: "
            f"expected=1 observed={len(candidates)} topology={topology}"
        )

    line_number, raw, match = candidates[0]
    original_include = match.group(1)
    recorded_forcefield_name = Path(original_include).parent.name
    accepted_names = {
        forcefield_dir.name,
        *LEGACY_GROMACS_FORCEFIELD_DIRECTORY_NAMES,
    }
    if recorded_forcefield_name not in accepted_names:
        raise RuntimeError(
            "managed_gromacs_forcefield_include_name_mismatch: "
            f"recorded={recorded_forcefield_name} expected={forcefield_dir.name}"
        )

    original_path = _resolve_include(topology.parent, original_include)
    original_exists = original_path.is_file()
    original_sha256 = _sha256(original_path) if original_exists else None
    expected_sha256 = _sha256(expected)
    if (
        original_exists
        and original_path != expected
        and original_sha256 != expected_sha256
    ):
        raise RuntimeError(
            "managed_gromacs_forcefield_include_content_conflict: "
            f"recorded={original_path} expected={expected}"
        )

    original_is_local = bool(
        original_exists
        and original_path.is_relative_to(topology.parent.resolve())
    )
    forcefield_bundle = None
    portable_include = original_include
    applied = not original_is_local
    if applied:
        portable_forcefield_dir = topology.parent / forcefield_dir.name
        forcefield_bundle = materialize_topology_bundle(
            expected,
            portable_forcefield_dir / "forcefield.itp",
            resolver_roots=[forcefield_dir],
            audit_path=topology.parent
            / "gromacs_forcefield_bundle_staging_audit.json",
            stage="gromacs_forcefield_bundle_staging",
        )
        portable_include = f"{forcefield_dir.name}/forcefield.itp"
    if applied:
        lines[line_number - 1] = (
            raw[: match.start(1)]
            + portable_include
            + raw[match.end(1) :]
        )
        topology.write_text("".join(lines), encoding="utf-8")

    audit = {
        "created_at": utc_timestamp(),
        "phase": "managed_gromacs_forcefield_include_rebind",
        "policy_version": GROMACS_FORCEFIELD_INCLUDE_REBIND_POLICY_VERSION,
        "accepted": True,
        "applied": applied,
        "topology": str(topology),
        "line_number": line_number,
        "original_include": original_include,
        "original_resolved_path": str(original_path),
        "original_exists": original_exists,
        "original_sha256": original_sha256,
        "resolution": (
            "already_resolvable_equivalent"
            if original_is_local
            else (
                "external_include_materialized_as_local_bundle"
                if original_exists
                else "stale_include_materialized_as_local_bundle"
            )
        ),
        "expected_forcefield_dir": str(forcefield_dir),
        "expected_forcefield_sha256": expected_sha256,
        "portable_include": portable_include,
        "forcefield_bundle": forcefield_bundle,
    }
    if audit_path is not None:
        write_json(audit_path, audit)
    return audit


def _atomtype_definitions(files: Iterable[Path], atomtype: str) -> list[dict[str, Any]]:
    definitions: list[dict[str, Any]] = []
    for path in files:
        if not path.is_file():
            continue
        section = ""
        for line_number, raw in enumerate(
            path.read_text(encoding="utf-8", errors="ignore").splitlines(), start=1
        ):
            section_match = _SECTION_RE.match(raw)
            if section_match:
                section = section_match.group(1).strip().lower()
                continue
            line = raw.split(";", 1)[0].strip()
            fields = line.split()
            if section != "atomtypes" or not fields or fields[0] != atomtype:
                continue
            definition: dict[str, Any] = {
                "path": str(path),
                "line_number": line_number,
                "line": line,
                "fields": fields,
                "parseable": False,
            }
            if len(fields) >= 6:
                try:
                    definition.update(
                        {
                            "bond_type": fields[1] if len(fields) >= 7 else None,
                            "mass_Da": float(fields[-5]),
                            "charge_e": float(fields[-4]),
                            "particle_type": fields[-3],
                            "sigma_nm": float(fields[-2]),
                            "epsilon_kJ_mol": float(fields[-1]),
                            "parseable": True,
                        }
                    )
                except ValueError:
                    pass
            definitions.append(definition)
    return definitions


def _definition_matches_policy(definition: dict[str, Any]) -> bool:
    return bool(
        definition.get("parseable")
        and definition.get("bond_type") == GROMACS_WALL_BOND_TYPE
        and abs(float(definition["mass_Da"]) - GROMACS_WALL_MASS_DA) <= 1.0e-9
        and abs(float(definition["charge_e"]) - GROMACS_WALL_CHARGE_E) <= 1.0e-9
        and definition.get("particle_type") == GROMACS_WALL_PARTICLE_TYPE
        and abs(float(definition["sigma_nm"]) - GROMACS_WALL_SIGMA_NM) <= 1.0e-9
        and abs(float(definition["epsilon_kJ_mol"]) - GROMACS_WALL_EPSILON_KJ_MOL)
        <= 1.0e-9
    )


def _read_mdp_wall_requirements(mdp_paths: Iterable[Path]) -> dict[str, Any]:
    records: list[dict[str, Any]] = []
    required: list[str] = []
    for original in mdp_paths:
        path = Path(original).resolve()
        values: dict[str, str] = {}
        if path.is_file():
            for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
                line = raw.split(";", 1)[0].strip()
                if not line or "=" not in line:
                    continue
                key, value = (item.strip() for item in line.split("=", 1))
                values[key.lower()] = value
        nwall = int(float(values.get("nwall", "0").split()[0])) if values else 0
        atomtypes = values.get("wall-atomtype", "").split()
        if nwall > 0:
            required.extend(atomtypes)
        records.append(
            {
                "path": str(path),
                "exists": path.is_file(),
                "sha256": _sha256(path) if path.is_file() else None,
                "nwall": nwall,
                "wall_atomtypes": atomtypes,
            }
        )
    return {"files": records, "required_atomtypes": sorted(set(required))}


def inspect_gromacs_wall_contract(
    topology: Path,
    *,
    mdp_paths: Iterable[Path] = (),
    require_wall: bool = False,
) -> dict[str, Any]:
    topology = topology.resolve()
    files, missing_includes = _collect_includes(topology)
    definitions = _atomtype_definitions(files, GROMACS_WALL_ATOMTYPE)
    mdp = _read_mdp_wall_requirements(mdp_paths)
    required_atomtypes = set(mdp["required_atomtypes"])
    if require_wall:
        required_atomtypes.add(GROMACS_WALL_ATOMTYPE)
    missing_atomtypes = sorted(
        atomtype
        for atomtype in required_atomtypes
        if atomtype == GROMACS_WALL_ATOMTYPE and not definitions
    )
    conflicts = [row for row in definitions if not _definition_matches_policy(row)]
    duplicate = len(definitions) > 1
    top_lines = topology.read_text(encoding="utf-8", errors="ignore").splitlines()
    overlay_include_indices = [
        index
        for index, line in enumerate(top_lines)
        if _INCLUDE_RE.match(line)
        and _INCLUDE_RE.match(line).group(1) == GROMACS_WALL_OVERLAY_FILENAME
    ]
    forcefield_include_indices = [
        index
        for index, line in enumerate(top_lines)
        if _INCLUDE_RE.match(line)
        and "forcefield.itp" in _INCLUDE_RE.match(line).group(1)
    ]
    first_moleculetype = next(
        (
            index
            for index, line in enumerate(top_lines)
            if (_SECTION_RE.match(line) and _SECTION_RE.match(line).group(1).strip().lower() == "moleculetype")
        ),
        None,
    )
    include_order_valid = bool(
        not overlay_include_indices
        or first_moleculetype is None
        or max(overlay_include_indices) < first_moleculetype
    )
    include_after_forcefield = bool(
        not overlay_include_indices
        or not forcefield_include_indices
        or min(overlay_include_indices) > max(forcefield_include_indices)
    )
    accepted = bool(
        topology.is_file()
        and not missing_includes
        and not missing_atomtypes
        and not conflicts
        and not duplicate
        and include_order_valid
        and include_after_forcefield
    )
    return {
        "created_at": utc_timestamp(),
        "phase": "gromacs_wall_contract_preflight",
        "accepted": accepted,
        "policy": gromacs_wall_parameter_payload(),
        "topology": str(topology),
        "topology_sha256": _sha256(topology) if topology.is_file() else None,
        "resolved_include_files": [str(path) for path in files],
        "missing_include_files": missing_includes,
        "wall_atomtype_definitions": definitions,
        "wall_atomtype_definition_count": len(definitions),
        "wall_atomtype_defined_exactly_once": len(definitions) == 1,
        "conflicting_definitions": conflicts,
        "duplicate_wall_atomtype": duplicate,
        "mdp_requirements": mdp,
        "required_atomtypes": sorted(required_atomtypes),
        "missing_atomtypes": missing_atomtypes,
        "overlay_include_before_first_moleculetype": include_order_valid,
        "overlay_include_after_forcefield": include_after_forcefield,
    }


def _write_topology_with_overlay_include(topology: Path) -> dict[str, Any]:
    lines = topology.read_text(encoding="utf-8", errors="ignore").splitlines()
    filtered: list[str] = []
    removed_legacy: list[str] = []
    for line in lines:
        match = _INCLUDE_RE.match(line)
        if match and match.group(1) in {
            GROMACS_WALL_OVERLAY_FILENAME,
            *LEGACY_GROMACS_WALL_OVERLAY_FILENAMES,
        }:
            if match.group(1) in LEGACY_GROMACS_WALL_OVERLAY_FILENAMES:
                removed_legacy.append(match.group(1))
            continue
        filtered.append(line)
    forcefield_indices = [
        index
        for index, line in enumerate(filtered)
        if (_INCLUDE_RE.match(line) and "forcefield.itp" in _INCLUDE_RE.match(line).group(1))
    ]
    first_moleculetype = next(
        (
            index
            for index, line in enumerate(filtered)
            if (_SECTION_RE.match(line) and _SECTION_RE.match(line).group(1).strip().lower() == "moleculetype")
        ),
        None,
    )
    insertion = forcefield_indices[-1] + 1 if forcefield_indices else 0
    if (
        first_moleculetype is not None
        and forcefield_indices
        and first_moleculetype <= forcefield_indices[-1]
    ):
        raise RuntimeError(
            "invalid_gromacs_include_order: forcefield.itp occurs after the first "
            "[ moleculetype ]"
        )
    filtered[insertion:insertion] = [
        "",
        "; Include CrossParGen dry-2D GROMACS wall type",
        f'#include "{GROMACS_WALL_OVERLAY_FILENAME}"',
    ]
    topology.write_text("\n".join(filtered) + "\n", encoding="utf-8")
    return {"include_line_index_zero_based": insertion + 2, "legacy_includes_removed": removed_legacy}


def _remove_managed_overlay_includes(topology: Path) -> dict[str, Any]:
    lines = topology.read_text(encoding="utf-8", errors="ignore").splitlines()
    filtered: list[str] = []
    removed: list[str] = []
    managed = {
        GROMACS_WALL_OVERLAY_FILENAME,
        *LEGACY_GROMACS_WALL_OVERLAY_FILENAMES,
    }
    for line in lines:
        match = _INCLUDE_RE.match(line)
        if match and match.group(1) in managed:
            removed.append(match.group(1))
            continue
        filtered.append(line)
    if removed:
        topology.write_text("\n".join(filtered) + "\n", encoding="utf-8")
    return {
        "include_line_index_zero_based": None,
        "legacy_includes_removed": [
            name for name in removed if name in LEGACY_GROMACS_WALL_OVERLAY_FILENAMES
        ],
        "managed_includes_removed": removed,
    }


def provision_gromacs_wall_contract(
    topology: Path,
    *,
    mdp_paths: Iterable[Path] = (),
    require_wall: bool = True,
    forcefield_dir: Path | None = None,
    audit_path: Path | None = None,
    stage: str | None = None,
) -> dict[str, Any]:
    topology = topology.resolve()
    mdp_paths = tuple(Path(path) for path in mdp_paths)
    if not topology.is_file():
        raise FileNotFoundError(topology)

    forcefield_include_rebind = None
    if forcefield_dir is not None:
        forcefield_include_rebind = rebind_managed_forcefield_include(
            topology,
            forcefield_dir,
            audit_path=topology.parent
            / "gromacs_forcefield_include_rebind_audit.json",
        )

    files, _missing = _collect_includes(topology)
    definitions = _atomtype_definitions(files, GROMACS_WALL_ATOMTYPE)
    conflicts = [row for row in definitions if not _definition_matches_policy(row)]
    if conflicts:
        failure = inspect_gromacs_wall_contract(
            topology, mdp_paths=mdp_paths, require_wall=require_wall
        )
        failure.update(
            {
                "phase": "gromacs_wall_contract_provision",
                "stage": stage,
                "provisioned": False,
                "blocker": "conflicting_gromacs_wall_atomtype",
                "helper_sha256": _sha256(Path(__file__).resolve()),
            }
        )
        if audit_path is not None:
            write_json(audit_path, failure)
        raise RuntimeError(
            "conflicting_gromacs_wall_atomtype: W does not match the CrossParGen "
            f"policy: {conflicts}"
        )

    overlay = topology.parent / GROMACS_WALL_OVERLAY_FILENAME
    legacy_definition = any(
        Path(str(row["path"])).name in LEGACY_GROMACS_WALL_OVERLAY_FILENAMES
        for row in definitions
    )
    non_overlay_definitions = [
        row
        for row in definitions
        if Path(str(row["path"])).name
        not in {GROMACS_WALL_OVERLAY_FILENAME, *LEGACY_GROMACS_WALL_OVERLAY_FILENAMES}
    ]
    use_overlay = not non_overlay_definitions
    include_edit: dict[str, Any] = {
        "include_line_index_zero_based": None,
        "legacy_includes_removed": [],
    }
    if use_overlay:
        if overlay.is_symlink():
            overlay.unlink()
        overlay.write_text(_overlay_text(), encoding="utf-8")
        include_edit = _write_topology_with_overlay_include(topology)
    elif len(non_overlay_definitions) > 1:
        failure = inspect_gromacs_wall_contract(
            topology, mdp_paths=mdp_paths, require_wall=require_wall
        )
        failure.update(
            {
                "phase": "gromacs_wall_contract_provision",
                "stage": stage,
                "provisioned": False,
                "blocker": "duplicate_gromacs_wall_atomtype",
                "helper_sha256": _sha256(Path(__file__).resolve()),
            }
        )
        if audit_path is not None:
            write_json(audit_path, failure)
        raise RuntimeError(
            "duplicate_gromacs_wall_atomtype: W is defined more than once outside "
            "the managed CrossParGen overlay"
        )
    else:
        include_edit = _remove_managed_overlay_includes(topology)

    preflight = inspect_gromacs_wall_contract(
        topology, mdp_paths=mdp_paths, require_wall=require_wall
    )
    audit = {
        **preflight,
        "phase": "gromacs_wall_contract_provision",
        "stage": stage,
        "provisioned": use_overlay,
        "applied": use_overlay,
        "overlay": str(overlay) if use_overlay else None,
        "overlay_sha256": _sha256(overlay) if use_overlay else None,
        "legacy_overlay_detected": legacy_definition,
        "legacy_overlay_migrated": bool(
            legacy_definition or include_edit["legacy_includes_removed"]
        ),
        "include_edit": include_edit,
        "helper_sha256": _sha256(Path(__file__).resolve()),
        "molecular_atom_assignment_count": 0,
        "forcefield_include_rebind": forcefield_include_rebind,
    }
    if audit_path is not None:
        write_json(audit_path, audit)
    if not audit["accepted"]:
        missing = ", ".join(audit["missing_atomtypes"]) or "none"
        raise RuntimeError(
            "gromacs_wall_contract_preflight_failed: "
            f"missing_atomtypes={missing} duplicate={audit['duplicate_wall_atomtype']} "
            f"conflicts={len(audit['conflicting_definitions'])} "
            f"missing_includes={len(audit['missing_include_files'])}"
        )
    return audit


def preflight_gromacs_wall_contract(
    topology: Path,
    mdp_path: Path,
    *,
    audit_path: Path | None = None,
    stage: str | None = None,
) -> dict[str, Any]:
    audit = inspect_gromacs_wall_contract(topology, mdp_paths=[mdp_path])
    audit["stage"] = stage
    audit["helper_sha256"] = _sha256(Path(__file__).resolve())
    if audit_path is not None:
        write_json(audit_path, audit)
    if not audit["accepted"]:
        missing = ", ".join(audit["missing_atomtypes"]) or "none"
        raise RuntimeError(
            "gromacs_wall_contract_preflight_failed: "
            f"missing_gromacs_wall_atomtype={missing} topology={topology} mdp={mdp_path} "
            f"missing_includes={len(audit['missing_include_files'])}"
        )
    return audit
