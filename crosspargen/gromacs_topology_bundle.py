from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
from pathlib import Path
from typing import Any, Iterable

from .audit import resolve_topology_include, utc_timestamp, write_json


TOPOLOGY_BUNDLE_POLICY_VERSION = "crosspargen_gromacs_topology_bundle_v1"
_INCLUDE_RE = re.compile(r'^\s*#\s*include\s+["<]([^">]+)[">]')


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _stable_hash(payload: Any) -> str:
    encoded = json.dumps(
        payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")
    return hashlib.sha256(encoded).hexdigest()


def _safe_relative_path(parent: Path, include: str) -> Path | None:
    candidate = Path(os.path.normpath(str(parent / include)))
    if candidate.is_absolute() or candidate == Path(".."):
        return None
    if candidate.parts and candidate.parts[0] == "..":
        return None
    return candidate


def _is_within(path: Path, root: Path) -> bool:
    try:
        path.resolve().relative_to(root.resolve())
    except ValueError:
        return False
    return True


def inspect_topology_bundle(
    topology: Path,
    *,
    resolver_roots: Iterable[Path] = (),
) -> dict[str, Any]:
    """Inspect an include closure while retaining logical relative paths."""

    topology = topology.resolve()
    root = topology.parent
    roots = [Path(path).resolve() for path in resolver_roots]
    files: dict[tuple[str, str], dict[str, Any]] = {}
    includes: list[dict[str, Any]] = []
    missing: list[dict[str, Any]] = []
    unsafe: list[dict[str, Any]] = []
    visited: set[tuple[Path, str | None]] = set()

    def visit(actual: Path, logical: Path | None, kind: str) -> None:
        actual = actual.resolve()
        key = (actual, str(logical) if logical is not None else None)
        if key in visited:
            return
        visited.add(key)
        file_key = (kind, str(logical) if logical is not None else str(actual))
        files[file_key] = {
            "kind": kind,
            "source": str(actual),
            "relative_path": str(logical) if logical is not None else None,
            "exists": actual.is_file(),
            "sha256": _sha256(actual) if actual.is_file() else None,
            "source_is_symlink": (
                bool((root / logical).is_symlink()) if logical is not None else False
            ),
        }
        if not actual.is_file():
            return
        for line_number, raw in enumerate(
            actual.read_text(encoding="utf-8", errors="ignore").splitlines(),
            start=1,
        ):
            match = _INCLUDE_RE.match(raw)
            if not match:
                continue
            include = match.group(1)
            row: dict[str, Any] = {
                "included_from": str(actual),
                "included_from_relative": (
                    str(logical) if logical is not None else None
                ),
                "line_number": line_number,
                "include": include,
            }
            include_path = Path(include)
            if include_path.is_absolute():
                child = resolve_topology_include(actual, include)
                row.update(
                    {
                        "kind": "external_absolute",
                        "resolved": str(child),
                        "exists": child.is_file(),
                    }
                )
                includes.append(row)
                if child.is_file():
                    visit(child, None, "external_absolute")
                else:
                    missing.append(row)
                continue

            if logical is None:
                # Relative includes inside an absolute or managed external
                # file are resolved from that file, not from the bundle root.
                child = (actual.parent / include_path).resolve()
                row.update(
                    {
                        "kind": "external_dependency",
                        "resolved": str(child),
                        "exists": child.is_file(),
                    }
                )
                includes.append(row)
                if child.is_file():
                    visit(child, None, "external_dependency")
                else:
                    missing.append(row)
                continue

            logical_parent = logical.parent if logical is not None else Path(".")
            child_logical = _safe_relative_path(logical_parent, include)
            if child_logical is None:
                row.update({"kind": "unsafe_relative", "exists": False})
                includes.append(row)
                unsafe.append(row)
                continue

            local_candidate = root / child_logical
            if local_candidate.is_file():
                resolved_local = local_candidate.resolve()
                allowed_symlink_target = bool(
                    _is_within(resolved_local, root)
                    or any(_is_within(resolved_local, resolver) for resolver in roots)
                )
                if not allowed_symlink_target:
                    row.update(
                        {
                            "kind": "unsafe_symlink_escape",
                            "resolved": str(resolved_local),
                            "target_relative": str(child_logical),
                            "exists": True,
                        }
                    )
                    includes.append(row)
                    unsafe.append(row)
                    continue
                row.update(
                    {
                        "kind": "local_relative",
                        "resolved": str(resolved_local),
                        "target_relative": str(child_logical),
                        "exists": True,
                        "resolved_inside_bundle_root": _is_within(
                            resolved_local, root
                        ),
                    }
                )
                includes.append(row)
                visit(local_candidate, child_logical, "local_relative")
                continue

            external = next(
                (
                    (resolver / child_logical).resolve()
                    for resolver in roots
                    if (resolver / child_logical).is_file()
                ),
                None,
            )
            if external is not None:
                row.update(
                    {
                        "kind": "managed_resolver",
                        "resolved": str(external),
                        "target_relative": str(child_logical),
                        "exists": True,
                    }
                )
                includes.append(row)
                visit(external, child_logical, "local_relative")
                continue

            row.update(
                {
                    "kind": "missing_relative",
                    "target_relative": str(child_logical),
                    "exists": False,
                }
            )
            includes.append(row)
            missing.append(row)

    if topology.is_file():
        visit(topology, Path(topology.name), "topology_root")
    else:
        missing.append(
            {
                "included_from": str(topology),
                "include": "<root>",
                "kind": "missing_root",
                "exists": False,
            }
        )

    file_rows = sorted(
        files.values(),
        key=lambda row: (
            str(row.get("relative_path") or ""),
            str(row.get("source") or ""),
        ),
    )
    digest_rows = [
        {
            "kind": row["kind"],
            "relative_path": row["relative_path"],
            "sha256": row["sha256"],
        }
        for row in file_rows
    ]
    return {
        "created_at": utc_timestamp(),
        "policy_version": TOPOLOGY_BUNDLE_POLICY_VERSION,
        "topology": str(topology),
        "accepted": bool(topology.is_file() and not missing and not unsafe),
        "files": file_rows,
        "includes": includes,
        "missing_include_files": missing,
        "unsafe_include_paths": unsafe,
        "bundle_sha256": _stable_hash(digest_rows),
    }


def _prepare_regular_target(target: Path, root: Path) -> None:
    root = root.resolve()
    root.mkdir(parents=True, exist_ok=True)
    relative = target.relative_to(root)
    current = root
    for part in relative.parts[:-1]:
        current = current / part
        if current.is_symlink():
            current.unlink()
        current.mkdir(exist_ok=True)
    if target.is_symlink() or target.exists():
        if target.is_dir() and not target.is_symlink():
            raise RuntimeError(f"topology bundle target is a directory: {target}")
        target.unlink()


def materialize_topology_bundle(
    source_topology: Path,
    target_topology: Path,
    *,
    resolver_roots: Iterable[Path] = (),
    audit_path: Path | None = None,
    stage: str = "topology_bundle_materialization",
) -> dict[str, Any]:
    """Copy a topology and its relative include closure as regular files."""

    source_topology = source_topology.resolve()
    target_topology = target_topology.resolve()
    source = inspect_topology_bundle(
        source_topology, resolver_roots=resolver_roots
    )
    if not source["accepted"]:
        raise RuntimeError(
            "incomplete_gromacs_topology_source_bundle: "
            f"missing={len(source['missing_include_files'])} "
            f"unsafe={len(source['unsafe_include_paths'])}"
        )
    target_root = target_topology.parent
    roots = [Path(path).resolve() for path in resolver_roots]

    def portable_relative(row: dict[str, Any]) -> Path | None:
        relative_value = row.get("relative_path")
        if relative_value:
            return Path(str(relative_value))
        source_path = Path(str(row["source"])).resolve()
        candidates: list[Path] = []
        for resolver in roots:
            try:
                candidates.append(source_path.relative_to(resolver))
            except ValueError:
                continue
        if not candidates:
            return None
        return min(candidates, key=lambda path: (len(path.parts), str(path)))

    source_to_relative: dict[Path, Path] = {
        source_topology: Path(target_topology.name)
    }
    unportable_external: list[dict[str, Any]] = []
    for row in source["files"]:
        source_path = Path(str(row["source"])).resolve()
        if source_path == source_topology:
            continue
        relative = portable_relative(row)
        if relative is None:
            if row.get("kind") in {"external_absolute", "external_dependency"}:
                unportable_external.append(row)
            continue
        previous = source_to_relative.get(source_path)
        if previous is not None and previous != relative:
            raise RuntimeError(
                "ambiguous_gromacs_topology_bundle_target: "
                f"{source_path} -> {previous} or {relative}"
            )
        source_to_relative[source_path] = relative
    if unportable_external:
        raise RuntimeError(
            "unportable_absolute_gromacs_topology_include: provide a managed "
            "resolver root containing every absolute dependency; unresolved="
            + ",".join(str(row["source"]) for row in unportable_external)
        )

    copied: list[dict[str, Any]] = []
    for row in source["files"]:
        source_path = Path(str(row["source"])).resolve()
        relative = source_to_relative.get(source_path)
        if relative is None:
            continue
        target = target_root / relative
        _prepare_regular_target(target, target_root)
        shutil.copy2(source_path, target, follow_symlinks=True)
        copied.append(
            {
                "source": row["source"],
                "target": str(target),
                "relative_path": str(relative),
                "sha256": _sha256(target),
                "target_is_symlink": target.is_symlink(),
            }
        )

    rewritten_absolute_includes: list[dict[str, Any]] = []
    for source_path, relative in source_to_relative.items():
        target = target_root / relative
        if not target.is_file():
            continue
        lines = target.read_text(encoding="utf-8", errors="ignore").splitlines(True)
        changed = False
        rewritten: list[str] = []
        for line_number, raw in enumerate(lines, start=1):
            match = _INCLUDE_RE.match(raw)
            if not match or not Path(match.group(1)).is_absolute():
                rewritten.append(raw)
                continue
            dependency = resolve_topology_include(source_path, match.group(1))
            dependency_relative = source_to_relative.get(dependency)
            if dependency_relative is None:
                raise RuntimeError(
                    "unportable_absolute_gromacs_topology_include: "
                    f"{source_path}:{line_number}: {dependency}"
                )
            replacement = os.path.relpath(
                target_root / dependency_relative,
                start=target.parent,
            )
            rewritten.append(
                raw[: match.start(1)]
                + Path(replacement).as_posix()
                + raw[match.end(1) :]
            )
            rewritten_absolute_includes.append(
                {
                    "source_file": str(source_path),
                    "target_file": str(target),
                    "line_number": line_number,
                    "original_include": match.group(1),
                    "portable_include": Path(replacement).as_posix(),
                }
            )
            changed = True
        if changed:
            target.write_text("".join(rewritten), encoding="utf-8")

    target = inspect_topology_bundle(
        target_topology
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": stage,
        "policy_version": TOPOLOGY_BUNDLE_POLICY_VERSION,
        "accepted": bool(target["accepted"]),
        "source_topology": str(source_topology),
        "target_topology": str(target_topology),
        "source_bundle": source,
        "target_bundle": target,
        "copied_files": copied,
        "rewritten_absolute_includes": rewritten_absolute_includes,
        "portable_without_resolver_roots": bool(target["accepted"]),
        "all_targets_regular_files": all(
            not Path(row["target"]).is_symlink() for row in copied
        ),
    }
    if audit_path is not None:
        write_json(audit_path, audit)
    if not audit["accepted"]:
        raise RuntimeError(
            "incomplete_gromacs_topology_target_bundle: "
            f"missing={len(target['missing_include_files'])} "
            f"unsafe={len(target['unsafe_include_paths'])}"
        )
    return audit


def assess_topology_bundle_migration(
    published_topology: Path,
    provenance_topology: Path,
    *,
    trusted_provenance_sha256: str | None,
    resolver_roots: Iterable[Path] = (),
) -> dict[str, Any]:
    """Assess whether missing published includes can be restored from provenance."""

    published = inspect_topology_bundle(
        published_topology, resolver_roots=resolver_roots
    )
    provenance_topology = provenance_topology.resolve()
    provenance_hash = (
        _sha256(provenance_topology) if provenance_topology.is_file() else None
    )
    provenance_trusted = bool(
        trusted_provenance_sha256
        and provenance_hash == trusted_provenance_sha256
    )
    source = inspect_topology_bundle(
        provenance_topology, resolver_roots=resolver_roots
    )
    source_files = {
        str(row["relative_path"]): row
        for row in source["files"]
        if row.get("relative_path")
        and row.get("kind") in {"topology_root", "local_relative"}
    }
    restorable: list[dict[str, Any]] = []
    unrestorable: list[dict[str, Any]] = []
    for row in published["missing_include_files"]:
        relative = str(row.get("target_relative") or "")
        source_row = source_files.get(relative)
        evidence = {
            "relative_path": relative,
            "published_missing": row,
            "source": source_row,
        }
        if source_row and Path(str(source_row["source"])).is_file():
            restorable.append(evidence)
        else:
            unrestorable.append(evidence)
    repairable = bool(
        not published["unsafe_include_paths"]
        and provenance_trusted
        and source["accepted"]
        and published["missing_include_files"]
        and not unrestorable
    )
    return {
        "created_at": utc_timestamp(),
        "phase": "topology_bundle_migration_assessment",
        "policy_version": TOPOLOGY_BUNDLE_POLICY_VERSION,
        "accepted": bool(published["accepted"] or repairable),
        "already_complete": bool(published["accepted"]),
        "repairable": repairable,
        "published_bundle": published,
        "provenance_bundle": source,
        "provenance_topology_sha256": provenance_hash,
        "trusted_provenance_sha256": trusted_provenance_sha256,
        "provenance_trusted": provenance_trusted,
        "restorable_dependencies": restorable,
        "unrestorable_dependencies": unrestorable,
    }


def migrate_topology_bundle_from_provenance(
    published_topology: Path,
    provenance_topology: Path,
    *,
    trusted_provenance_sha256: str | None,
    resolver_roots: Iterable[Path] = (),
    audit_path: Path | None = None,
) -> dict[str, Any]:
    """Restore the complete local include closure from a trusted topology probe."""

    published_topology = published_topology.resolve()
    provenance_topology = provenance_topology.resolve()
    assessment = assess_topology_bundle_migration(
        published_topology,
        provenance_topology,
        trusted_provenance_sha256=trusted_provenance_sha256,
        resolver_roots=resolver_roots,
    )
    copied: list[dict[str, Any]] = []
    if assessment["repairable"]:
        source_files = {
            str(row["relative_path"]): row
            for row in assessment["provenance_bundle"]["files"]
            if row.get("relative_path")
            and row.get("kind") == "local_relative"
        }
        target_root = published_topology.parent
        # Copy the complete local closure, not only the first missing include.
        # A generated posre.itp may itself include files in a nested directory;
        # those dependencies cannot be discovered from the incomplete published
        # bundle until posre.itp has been restored.
        for relative, source_row in sorted(source_files.items()):
            target = target_root / relative
            if target.exists() or target.is_symlink():
                continue
            _prepare_regular_target(target, target_root)
            shutil.copy2(
                Path(str(source_row["source"])), target, follow_symlinks=True
            )
            copied.append(
                {
                    "source": source_row["source"],
                    "target": str(target),
                    "relative_path": relative,
                    "sha256": _sha256(target),
                    "target_is_symlink": target.is_symlink(),
                }
            )
    final_bundle = inspect_topology_bundle(
        published_topology, resolver_roots=resolver_roots
    )
    audit = {
        "created_at": utc_timestamp(),
        "phase": "topology_bundle_provenance_migration",
        "policy_version": TOPOLOGY_BUNDLE_POLICY_VERSION,
        "accepted": bool(final_bundle["accepted"]),
        "applied": bool(copied),
        "assessment": assessment,
        "copied_files": copied,
        "final_bundle": final_bundle,
    }
    if audit_path is not None:
        write_json(audit_path, audit)
    return audit
