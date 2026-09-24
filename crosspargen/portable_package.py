"""Immutable, portable chemistry packages for repeated CrossParGen builds."""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import stat
import tempfile
import zipfile
from pathlib import Path, PurePosixPath
from typing import Any

from . import __version__
from .academic_opls_parameterization import (
    SUPPORTED_ACADEMIC_OPLS_BACKENDS,
    backend_root_name,
)
from .audit import read_json


CPGPKG_SCHEMA = "crosspargen.cpgpkg/v1"
CHAIN_SOURCE_SCHEMA = "crosspargen.uncrosslinked_chain_source/v2"
_ZIP_TIMESTAMP = (1980, 1, 1, 0, 0, 0)
_REQUIRED_FORCEFIELD_FILES = (
    "forcefield.itp",
    "ffnonbonded.itp",
    "ffbonded.itp",
    "aminoacids.rtp",
    "specbond.dat",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def system_slug(value: str) -> str:
    """Return a GROMACS- and filename-safe, human-readable system name."""

    slug = re.sub(r"[^A-Za-z0-9]+", "_", value.strip()).strip("_").upper()
    if not slug:
        raise ValueError("The chemistry package system name is empty")
    return slug


def infer_package_system_name(package_dir: Path) -> str:
    chemical = package_dir / "chemical_input_audit.json"
    normalized = package_dir / "normalized_chemical_input.json"
    for path in (chemical, normalized):
        if not path.is_file():
            continue
        payload = read_json(path)
        for key in ("name", "system", "polymer"):
            if payload.get(key):
                return str(payload[key])
    return package_dir.name


def forcefield_directory_name(system_name: str, backend: str) -> str:
    backend_label = re.sub(r"[^A-Za-z0-9]+", "_", backend).strip("_").upper()
    base = system_slug(system_name)
    for charge_suffix in ("_CM1A_LBCC", "_CM1A", "_RESP"):
        if base.endswith(charge_suffix):
            base = base[: -len(charge_suffix)]
            break
    backend_family = backend_label.removesuffix("_FULL")
    if base.endswith(f"_{backend_family}"):
        base = base[: -(len(backend_family) + 1)]
    return f"{base}_{backend_label}.ff"


def _single_forcefield(package_dir: Path) -> Path:
    candidates = sorted(
        path
        for path in (package_dir / "generated_forcefield").glob("*.ff")
        if path.is_dir()
    )
    if len(candidates) != 1:
        raise RuntimeError(
            "A portable chemistry package requires exactly one generated *.ff "
            f"directory; found {[path.name for path in candidates]}"
        )
    return candidates[0]


def normalize_forcefield_directory(
    package_dir: Path,
    *,
    system_name: str | None = None,
) -> Path:
    """Give the active force field a system-qualified name in-place."""

    package_dir = package_dir.resolve()
    normalized = read_json(package_dir / "normalized_chemical_input.json")
    backend = str(normalized.get("force_field_backend") or "generated-opls")
    name = system_name or infer_package_system_name(package_dir)
    source = _single_forcefield(package_dir)
    target = source.with_name(forcefield_directory_name(name, backend))
    if source != target:
        if target.exists():
            raise FileExistsError(target)
        source.rename(target)

    source_contract = package_dir / "uncrosslinked_chain_source/source.json"
    if source_contract.is_file():
        payload = read_json(source_contract)
        payload["active_forcefield"] = target.name
        source_contract.write_text(
            json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )

    if backend in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        root = backend_root_name(backend)
        audit_path = package_dir / root / f"{root}_audit.json"
        if audit_path.is_file():
            payload = read_json(audit_path)
            payload["forcefield_dir"] = f"generated_forcefield/{target.name}"
            audit_path.write_text(
                json.dumps(payload, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
    return target


def normalize_portable_chain_source_contract(package_dir: Path) -> dict[str, Any]:
    """Remove build-specific packing defaults from a portable chain source."""

    source_path = package_dir / "uncrosslinked_chain_source/source.json"
    if not source_path.is_file():
        raise FileNotFoundError(source_path)
    payload = read_json(source_path)
    legacy_box = payload.pop("box_nm", None)
    legacy_packing = {
        key: payload.pop(key)
        for key in (
            "minimum_interchain_distance_nm",
            "maximum_trials_per_chain",
            "random_seed",
        )
        if key in payload
    }
    payload["schema"] = CHAIN_SOURCE_SCHEMA
    payload["source_role"] = "portable_single_chain_geometry"
    existing_provenance = payload.get("box_provenance") or {}
    normalized_provenance = {
        **existing_provenance,
        "source": existing_provenance.get(
            "source",
            (
                "legacy_unclassified_build_context"
                if legacy_box is not None
                else "portable_single_chain_geometry"
            ),
        ),
        "usable_as_build_default": False,
        "migration_note": (
            "The recorded box belonged to the source-producing build and is "
            "not inherited by later dry2d or bulk3d builds."
        ),
    }
    if legacy_box is not None:
        normalized_provenance["legacy_box_nm"] = legacy_box
    payload["box_provenance"] = normalized_provenance
    if legacy_packing:
        payload["legacy_packing_context"] = legacy_packing
    source_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return payload


def audit_parameterized_package(
    package_dir: Path,
    *,
    require_topology_probe: bool = True,
) -> dict[str, Any]:
    """Fail closed unless chemistry, RESP, coverage, FF and topology gates pass."""

    package_dir = package_dir.resolve()
    failures: list[str] = []
    required_root = (
        "normalized_chemical_input.json",
        "chemical_input_audit.json",
        "copolymer_input_package_summary.json",
        "residue_state_plan.json",
        "cu_state_resp_fit_audit.json",
        "cu_state_residue_charge_table.csv",
        "cu_state_constrained_resp_charges.json",
        "cu_state_rounded_residue_resp_charges.json",
    )
    for name in required_root:
        if not (package_dir / name).is_file():
            failures.append(f"missing required chemistry file: {name}")

    normalized: dict[str, Any] = {}
    normalized_path = package_dir / "normalized_chemical_input.json"
    if normalized_path.is_file():
        normalized = read_json(normalized_path)
    backend = str(normalized.get("force_field_backend") or "")

    typing_path = package_dir / "cu_state_projected_atom_types_audit.json"
    typing = read_json(typing_path) if typing_path.is_file() else {}
    typing_ok = bool(typing.get("success", typing.get("accepted", False)))
    missing_types = int(typing.get("missing_atom_type_count", 0) or 0)

    resp_path = package_dir / "cu_state_resp_fit_audit.json"
    resp = read_json(resp_path) if resp_path.is_file() else {}
    if not resp.get("success") or not resp.get("production_ready"):
        failures.append("CU/state RESP is not successful and production-ready")
    if int(resp.get("uncovered_projected_atom_count", 0) or 0) != 0:
        failures.append("RESP contains uncovered projected atoms")

    coverage_path = package_dir / "cu_state_bonded_coverage.json"
    coverage = read_json(coverage_path) if coverage_path.is_file() else {}
    if not coverage.get("accepted"):
        failures.append("bonded-parameter coverage is not accepted")
    if int(coverage.get("unresolved_unique_requirement_count", 0) or 0) != 0:
        failures.append("bonded-parameter coverage contains unresolved requirements")

    backend_audit: dict[str, Any] = {}
    if backend in SUPPORTED_ACADEMIC_OPLS_BACKENDS:
        root = backend_root_name(backend)
        backend_path = package_dir / root / f"{root}_audit.json"
        backend_audit = read_json(backend_path) if backend_path.is_file() else {}
        if not backend_audit.get("success") or not backend_audit.get(
            "production_ready"
        ):
            failures.append(f"{backend} parameterization is not production-ready")
        isolation = backend_audit.get("source_isolation_gate", {})
        if not isolation.get("accepted"):
            failures.append(f"{backend} source-isolation gate is not accepted")
        # Academic OPLS backends deliberately bypass the historical Foyer
        # projection audit. Their complete fragment-assignment audit is the
        # authoritative atom-typing gate.
        typing_ok = bool(
            backend_audit.get("success") and backend_audit.get("production_ready")
        )
        missing_types = 0
    if not typing_ok or missing_types:
        failures.append("CU/state atom typing is incomplete or contains missing types")

    forcefield: Path | None = None
    try:
        forcefield = _single_forcefield(package_dir)
        missing = [
            name for name in _REQUIRED_FORCEFIELD_FILES if not (forcefield / name).is_file()
        ]
        if missing:
            failures.append(f"force field is missing files: {', '.join(missing)}")
    except RuntimeError as exc:
        failures.append(str(exc))

    probe_path = package_dir / "polyconf_topology_probe_audit.json"
    probe = read_json(probe_path) if probe_path.is_file() else {}
    if require_topology_probe and not probe.get("accepted"):
        failures.append("PolyConf pdb2gmx/grompp topology probe is not accepted")

    source_path = package_dir / "uncrosslinked_chain_source/source.json"
    chain_source = read_json(source_path) if source_path.is_file() else {}
    if require_topology_probe and not chain_source.get("accepted"):
        failures.append("portable uncrosslinked-chain source is not accepted")

    return {
        "accepted": not failures,
        "package_dir": str(package_dir),
        "system_name": infer_package_system_name(package_dir),
        "force_field_backend": backend,
        "forcefield_dir": str(forcefield) if forcefield else None,
        "atom_typing_accepted": bool(typing_ok and not missing_types),
        "resp_production_ready": bool(resp.get("production_ready")),
        "coverage_accepted": bool(coverage.get("accepted")),
        "topology_probe_required": require_topology_probe,
        "topology_probe_accepted": bool(probe.get("accepted")),
        "source_isolation_accepted": bool(
            backend_audit.get("source_isolation_gate", {}).get("accepted", True)
        ),
        "failures": failures,
    }


def _payload_entries(payload_dir: Path) -> list[dict[str, Any]]:
    entries: list[dict[str, Any]] = []
    for path in sorted(p for p in payload_dir.rglob("*") if p.is_file()):
        if path.is_symlink():
            raise RuntimeError(f"Portable package payload cannot contain symlinks: {path}")
        relative = path.relative_to(payload_dir).as_posix()
        entries.append(
            {"path": relative, "size": path.stat().st_size, "sha256": sha256_file(path)}
        )
    return entries


def _package_id(metadata: dict[str, Any], entries: list[dict[str, Any]]) -> str:
    canonical = json.dumps(
        {"metadata": metadata, "files": entries},
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(canonical).hexdigest()


def _write_zip_member(
    archive: zipfile.ZipFile,
    name: str,
    data: bytes,
    *,
    mode: int = 0o444,
) -> None:
    info = zipfile.ZipInfo(name, _ZIP_TIMESTAMP)
    info.compress_type = zipfile.ZIP_DEFLATED
    info.external_attr = (stat.S_IFREG | mode) << 16
    archive.writestr(info, data)


def export_cpgpkg(
    source_package: Path,
    output: Path | None = None,
    *,
    system_name: str | None = None,
    require_topology_probe: bool = True,
) -> dict[str, Any]:
    """Create one deterministic, content-addressed ``.cpgpkg`` archive."""

    source_package = source_package.resolve()
    name = system_name or infer_package_system_name(source_package)
    slug = system_slug(name)
    output = (output or source_package / f"{slug}.cpgpkg").resolve()
    if output.suffix != ".cpgpkg":
        raise ValueError("Portable chemistry package output must end in .cpgpkg")
    output.parent.mkdir(parents=True, exist_ok=True)

    source_audit = audit_parameterized_package(
        source_package, require_topology_probe=require_topology_probe
    )
    if not source_audit["accepted"]:
        raise RuntimeError(
            "Portable package export blocked: " + "; ".join(source_audit["failures"])
        )

    with tempfile.TemporaryDirectory(prefix=".cpgpkg-", dir=output.parent) as temp_name:
        temp = Path(temp_name)
        payload = temp / "payload"
        # Reuse the exact, field-proven staging policy already exercised by
        # dry2d and bulk3d. The local import avoids a module import cycle.
        from .dry2d_integrated import _copy_required_package

        staging = _copy_required_package(source_package, payload, system=slug)
        if not staging.get("accepted"):
            raise RuntimeError(f"Portable package staging failed: {staging}")
        # This audit describes the ephemeral staging operation and embeds its
        # temporary path. It is deliberately excluded from immutable chemistry.
        (payload / "rtp_forcefield_reuse_audit.json").unlink(missing_ok=True)
        forcefield = normalize_forcefield_directory(payload, system_name=name)
        normalize_portable_chain_source_contract(payload)

        entries = _payload_entries(payload)
        normalized = read_json(payload / "normalized_chemical_input.json")
        metadata = {
            "schema": CPGPKG_SCHEMA,
            "crosspargen_version": __version__,
            "system_name": name,
            "system_slug": slug,
            "force_field_backend": normalized.get("force_field_backend"),
            "forcefield_directory": forcefield.name,
            "chemistry_sha256": sha256_file(payload / "normalized_chemical_input.json"),
        }
        package_id = _package_id(metadata, entries)
        source_summary = read_json(source_package / "copolymer_input_package_summary.json")
        created_at = str(
            source_summary.get("created_at")
            or normalized.get("created_at")
            or "not-recorded"
        )
        manifest = {
            **metadata,
            "package_id": package_id,
            "created_at": created_at,
            "immutability": "Every payload file is size- and SHA256-locked by this manifest.",
            "supported_builds": ["dry_2d_membrane", "periodic_3d_bulk"],
            "parameterization_runtime_required": False,
            "boss_or_ligpargen_required_for_build": False,
            "gates": {
                key: source_audit[key]
                for key in (
                    "atom_typing_accepted",
                    "resp_production_ready",
                    "coverage_accepted",
                    "topology_probe_accepted",
                    "source_isolation_accepted",
                )
            },
            "files": entries,
        }
        manifest_bytes = (
            json.dumps(manifest, indent=2, sort_keys=True) + "\n"
        ).encode("utf-8")
        temporary_archive = temp / output.name
        with zipfile.ZipFile(
            temporary_archive,
            "w",
            compression=zipfile.ZIP_DEFLATED,
            compresslevel=6,
        ) as archive:
            _write_zip_member(archive, "manifest.json", manifest_bytes)
            for row in entries:
                path = payload / row["path"]
                _write_zip_member(archive, f"payload/{row['path']}", path.read_bytes())
        os.replace(temporary_archive, output)
    output.chmod(0o444)
    return {
        "accepted": True,
        "archive": str(output),
        "archive_sha256": sha256_file(output),
        "package_id": package_id,
        "system_name": name,
        "forcefield_directory": forcefield.name,
        "file_count": len(entries),
        "manifest": manifest,
    }


def _safe_member_name(name: str) -> bool:
    path = PurePosixPath(name)
    return bool(name) and not path.is_absolute() and ".." not in path.parts


def chain_source_portability_warnings(contract: dict[str, Any]) -> list[str]:
    """Describe legacy build context embedded in a portable chain source."""

    warnings: list[str] = []
    if contract.get("box_nm") is not None:
        warnings.append(
            "chain source contains legacy top-level box_nm; current CrossParGen "
            "ignores it, but this package should be re-exported before use with "
            "older CrossParGen versions"
        )
    legacy_packing_fields = sorted(
        key
        for key in (
            "minimum_interchain_distance_nm",
            "maximum_trials_per_chain",
            "random_seed",
        )
        if key in contract
    )
    if legacy_packing_fields:
        warnings.append(
            "chain source contains legacy top-level packing settings: "
            + ", ".join(legacy_packing_fields)
        )
    if contract.get("schema") != CHAIN_SOURCE_SCHEMA:
        warnings.append(
            "chain source does not use the current portable schema "
            f"{CHAIN_SOURCE_SCHEMA}"
        )
    provenance = contract.get("box_provenance") or {}
    if provenance.get("usable_as_build_default") is True:
        warnings.append(
            "chain source box provenance incorrectly permits reuse as a build default"
        )
    return warnings


def validate_cpgpkg(path: Path) -> dict[str, Any]:
    path = path.resolve()
    failures: list[str] = []
    warnings: list[str] = []
    manifest: dict[str, Any] = {}
    try:
        with zipfile.ZipFile(path) as archive:
            names = archive.namelist()
            if len(names) != len(set(names)):
                failures.append("archive contains duplicate member names")
            invalid = [name for name in names if not _safe_member_name(name)]
            if invalid:
                failures.append(f"archive contains unsafe member names: {invalid}")
            if "manifest.json" not in names:
                failures.append("manifest.json is missing")
            else:
                manifest = json.loads(archive.read("manifest.json"))
            if manifest.get("schema") != CPGPKG_SCHEMA:
                failures.append(f"unsupported schema: {manifest.get('schema')!r}")
            expected_names = {"manifest.json"}
            for row in manifest.get("files", []):
                member = f"payload/{row['path']}"
                expected_names.add(member)
                if member not in names:
                    failures.append(f"missing payload member: {member}")
                    continue
                data = archive.read(member)
                if len(data) != int(row["size"]):
                    failures.append(f"size mismatch: {member}")
                if hashlib.sha256(data).hexdigest() != row["sha256"]:
                    failures.append(f"SHA256 mismatch: {member}")
            extras = sorted(set(names) - expected_names)
            if extras:
                failures.append(f"unmanifested archive members: {extras}")
            chain_source_member = (
                "payload/uncrosslinked_chain_source/source.json"
            )
            if chain_source_member in names:
                chain_source = json.loads(archive.read(chain_source_member))
                warnings.extend(chain_source_portability_warnings(chain_source))
            else:
                warnings.append("portable chain-source contract is missing")
            metadata = {
                key: manifest.get(key)
                for key in (
                    "schema",
                    "crosspargen_version",
                    "system_name",
                    "system_slug",
                    "force_field_backend",
                    "forcefield_directory",
                    "chemistry_sha256",
                )
            }
            calculated_id = _package_id(metadata, manifest.get("files", []))
            if calculated_id != manifest.get("package_id"):
                failures.append("package_id does not match manifest content")
    except (OSError, zipfile.BadZipFile, json.JSONDecodeError, KeyError, TypeError) as exc:
        failures.append(f"{type(exc).__name__}: {exc}")
    return {
        "accepted": not failures,
        "archive": str(path),
        "archive_sha256": sha256_file(path) if path.is_file() else None,
        "package_id": manifest.get("package_id"),
        "system_name": manifest.get("system_name"),
        "forcefield_directory": manifest.get("forcefield_directory"),
        "file_count": len(manifest.get("files", [])),
        "failures": failures,
        "warnings": warnings,
        "manifest": manifest,
    }


def extract_cpgpkg(path: Path, extraction_root: Path) -> dict[str, Any]:
    """Validate and safely extract a package to a content-addressed directory."""

    validation = validate_cpgpkg(path)
    if not validation["accepted"]:
        raise RuntimeError("Invalid .cpgpkg: " + "; ".join(validation["failures"]))
    package_id = str(validation["package_id"])
    target = extraction_root.resolve() / package_id
    payload = target / "payload"
    marker = target / "manifest.json"
    if marker.is_file() and payload.is_dir():
        existing = read_json(marker)
        expected = {
            str(row["path"]): (int(row["size"]), str(row["sha256"]))
            for row in validation["manifest"]["files"]
        }
        observed_paths = {
            item.relative_to(payload).as_posix()
            for item in payload.rglob("*")
            if item.is_file()
        }
        cache_matches = observed_paths == set(expected)
        if cache_matches:
            for relative, (size, digest) in expected.items():
                item = payload / relative
                if item.stat().st_size != size or sha256_file(item) != digest:
                    cache_matches = False
                    break
        if existing.get("package_id") == package_id and cache_matches:
            return {**validation, "payload_dir": str(payload), "reused": True}

    extraction_root.mkdir(parents=True, exist_ok=True)
    temp = Path(tempfile.mkdtemp(prefix=f".{package_id[:12]}-", dir=extraction_root))
    try:
        with zipfile.ZipFile(path) as archive:
            manifest = validation["manifest"]
            for row in manifest["files"]:
                destination = temp / "payload" / row["path"]
                destination.parent.mkdir(parents=True, exist_ok=True)
                destination.write_bytes(archive.read(f"payload/{row['path']}"))
                destination.chmod(0o444)
            (temp / "manifest.json").write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            (temp / "manifest.json").chmod(0o444)
        if target.exists():
            shutil.rmtree(target)
        os.replace(temp, target)
    finally:
        if temp.exists():
            shutil.rmtree(temp)
    return {**validation, "payload_dir": str(payload), "reused": False}


def resolve_build_package(
    *,
    package_dir: str | None,
    chemistry_package: str | None,
    extraction_root: Path,
) -> tuple[Path, dict[str, Any] | None]:
    if bool(package_dir) == bool(chemistry_package):
        raise ValueError(
            "Supply exactly one of --package-dir or --chemistry-package"
        )
    if package_dir:
        return Path(package_dir).resolve(), None
    extracted = extract_cpgpkg(Path(str(chemistry_package)), extraction_root)
    return Path(extracted["payload_dir"]), extracted


__all__ = [
    "CPGPKG_SCHEMA",
    "audit_parameterized_package",
    "chain_source_portability_warnings",
    "export_cpgpkg",
    "extract_cpgpkg",
    "forcefield_directory_name",
    "infer_package_system_name",
    "normalize_forcefield_directory",
    "resolve_build_package",
    "sha256_file",
    "system_slug",
    "validate_cpgpkg",
]
