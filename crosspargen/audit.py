from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any


def utc_timestamp() -> str:
    return datetime.utcnow().isoformat(timespec="seconds") + "Z"


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def package_audit_path(package_dir: Path, path: Path) -> str:
    """Serialize package-owned artifacts without a job-local absolute prefix."""

    root = package_dir.expanduser().resolve()
    resolved = path.expanduser().resolve()
    if not resolved.is_relative_to(root):
        raise ValueError(f"Audit artifact is outside the package root: {resolved}")
    return resolved.relative_to(root).as_posix()


def resolve_package_audit_path(
    package_dir: Path,
    value: str | Path | None,
    *,
    fallback: Path | None = None,
) -> Path:
    """Resolve current and legacy package paths without trusting stale prefixes.

    Slurm jobs stage ``run/package`` below a private scratch directory.  Older
    audits serialized that private absolute prefix, which disappears after the
    transactional result sync.  A stale absolute path is accepted only when
    its suffix after the exact ``<run-dir>/<package-dir>`` anchor maps inside
    the current package.  No filesystem-wide basename search is performed.
    """

    root = package_dir.expanduser().resolve()

    def inside(candidate: Path) -> Path:
        resolved = candidate.expanduser().resolve()
        if not resolved.is_relative_to(root):
            raise ValueError(f"Package audit path escapes package root: {candidate}")
        return resolved

    fallback_path = inside(fallback) if fallback is not None else None
    if value in (None, ""):
        if fallback_path is None:
            raise ValueError("Package audit path is missing and has no fallback")
        return fallback_path

    recorded = Path(str(value)).expanduser()
    if not recorded.is_absolute():
        return inside(root / recorded)

    recorded = recorded.resolve()
    if recorded.is_relative_to(root):
        return recorded

    parts = recorded.parts
    anchor = (root.parent.name, root.name)
    rebased: Path | None = None
    for index in range(len(parts) - len(anchor), -1, -1):
        if tuple(parts[index : index + len(anchor)]) != anchor:
            continue
        suffix = parts[index + len(anchor) :]
        if suffix:
            rebased = inside(root.joinpath(*suffix))
            if rebased.exists():
                return rebased
        break

    if fallback_path is not None:
        return fallback_path
    if rebased is not None:
        return rebased
    raise ValueError(
        "Absolute audit path is not rooted in the active package and cannot "
        f"be rebased safely: {recorded}"
    )


def containing_run_package(path: Path) -> Path | None:
    """Return the enclosing ``run/package`` root for a generated artifact."""

    resolved = path.expanduser().resolve()
    for parent in (resolved, *resolved.parents):
        if parent.name == "package" and parent.parent.name == "run":
            return parent
    return None


def resolve_topology_include(parent_file: Path, include: str) -> Path:
    """Resolve an include, rebasing legacy private-workspace package paths."""

    token = Path(include).expanduser()
    if not token.is_absolute():
        return (parent_file.parent / token).resolve()
    resolved = token.resolve()
    if resolved.is_file():
        return resolved
    package_dir = containing_run_package(parent_file)
    if package_dir is None:
        return resolved
    try:
        return resolve_package_audit_path(package_dir, resolved)
    except ValueError:
        return resolved


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv_rows(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        keys: list[str] = []
        for row in rows:
            for key in row:
                if key not in keys:
                    keys.append(key)
        fieldnames = keys
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


@dataclass
class RequirementResult:
    requirement: str
    status: str
    evidence: str
    detail: dict[str, Any] = field(default_factory=dict)

    @property
    def passed(self) -> bool:
        return self.status == "pass"


@dataclass
class WorkflowAudit:
    workflow: str
    created_at: str = field(default_factory=utc_timestamp)
    requirements: list[RequirementResult] = field(default_factory=list)
    metadata: dict[str, Any] = field(default_factory=dict)

    @property
    def passed(self) -> bool:
        return bool(self.requirements) and all(item.passed for item in self.requirements)

    def add(self, requirement: str, status: str, evidence: str, **detail: Any) -> None:
        self.requirements.append(RequirementResult(requirement, status, evidence, detail))

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["passed"] = self.passed
        return data

    def write(self, path: Path) -> None:
        write_json(path, self.to_dict())
