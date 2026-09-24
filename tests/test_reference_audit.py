from __future__ import annotations

from pathlib import Path

from crosspargen.evidence import audit_reference_evidence
from crosspargen.references import ReferencePaths


def test_reference_audit_current_workspace() -> None:
    project_root = Path(__file__).resolve().parents[2]
    audit = audit_reference_evidence(ReferencePaths(project_root=project_root))
    assert audit.requirements
