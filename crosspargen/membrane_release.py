from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from .audit import write_json
from .gromacs_topology_bundle import _sha256, inspect_topology_bundle


RELEASE_MDP = "release_validation.mdp"


def validate_membrane_release(
    structure: Path, topology: Path, mdp: Path, *, gmx: str
) -> dict[str, Any]:
    """Run grompp on only the released inputs, outside the production tree."""
    result: dict[str, Any] = {
        "schema": "crosspargen.membrane_release/v1", "accepted": False,
        "structure": structure.name, "topology": topology.name, "files": [],
    }
    if not structure.is_file() or not topology.is_file() or not mdp.is_file():
        return {**result, "failure_reason": "release_input_missing"}
    root = topology.parent.resolve()
    closure = inspect_topology_bundle(topology)
    if (
        topology.is_symlink()
        or not closure["accepted"]
        or any(row["kind"] == "external_absolute" for row in closure["includes"])
        or any(
            row["source_is_symlink"] or not Path(row["source"]).is_relative_to(root)
            for row in closure["files"]
        )
    ):
        return {
            **result, "failure_reason": "nonportable_topology",
            "missing_includes": closure["missing_include_files"],
            "unsafe_include_paths": closure["unsafe_include_paths"],
        }
    if re.search(r"(?im)^[ \t]*include[ \t]*=[ \t]*[^;\s]", mdp.read_text(encoding="utf-8")):
        return {**result, "failure_reason": "mdp_external_include_path"}
    executable = shutil.which(gmx)
    if executable is None:
        return {**result, "failure_reason": "gromacs_executable_missing"}
    with tempfile.TemporaryDirectory(prefix="crosspargen-release-") as temporary:
        work = Path(temporary)
        staged = work / "inputs"
        staged.mkdir()
        for row in closure["files"]:
            relative = Path(row["relative_path"])
            target = staged / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(row["source"], target)
        copied_topology = staged / topology.name
        if inspect_topology_bundle(copied_topology)["bundle_sha256"] != closure["bundle_sha256"]:
            return {**result, "failure_reason": "topology_changed_during_copy"}
        root_coordinates = staged / structure.name
        if root_coordinates.exists():
            return {**result, "failure_reason": "release_filename_collision"}
        shutil.copyfile(structure, root_coordinates)
        copied_mdp = work / "release.mdp"
        shutil.copyfile(mdp, copied_mdp)
        empty_lib = work / "gmxlib"
        empty_lib.mkdir()
        result["files"] = [
            {"path": row["relative_path"], "sha256": row["sha256"]} for row in closure["files"]
        ] + [{"path": structure.name, "sha256": _sha256(root_coordinates)}]
        result["topology_bundle_sha256"] = closure["bundle_sha256"]
        result["mdp_sha256"] = _sha256(copied_mdp)
        try:
            completed = subprocess.run(
                [
                    str(Path(executable).absolute()), "grompp", "-f", str(copied_mdp),
                    "-c", root_coordinates.name, "-r", root_coordinates.name,
                    "-p", copied_topology.name, "-o", "release.tpr", "-po", "processed.mdp",
                ],
                cwd=staged, env={**os.environ, "GMXLIB": str(empty_lib)},
                capture_output=True, text=True, timeout=120, check=False,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            return {**result, "failure_reason": "release_grompp_execution_error", "error": str(exc)}
        result["grompp_returncode"] = completed.returncode
        if completed.returncode != 0 or not (staged / "release.tpr").is_file():
            return {
                **result, "failure_reason": "release_grompp_failed",
                "error": (completed.stdout + "\n" + completed.stderr)[-12000:],
            }
    return {**result, "accepted": True}


def record_membrane_release(
    structure: Path, mdp: Path, *, gmx: str, source_structure: Path | None
) -> dict[str, Any]:
    parent = structure.parent
    if source_structure is None or not source_structure.is_file():
        result = {"accepted": False, "failure_reason": "release_source_structure_missing"}
    else:
        result = validate_membrane_release(structure, parent / "topol.top", mdp, gmx=gmx)
        if result["accepted"]:
            target_mdp = parent / RELEASE_MDP
            shutil.copyfile(mdp, target_mdp)
            if _sha256(target_mdp) != result["mdp_sha256"]:
                result.update(accepted=False, failure_reason="mdp_changed_during_copy")
            result["files"].append({"path": RELEASE_MDP, "sha256": result["mdp_sha256"]})
    write_json(parent / "release_manifest.json", result)
    return result


def verify_release_copy(directory: Path, report: dict[str, Any]) -> bool:
    """Bind an existing successful grompp result to the copied bytes."""
    if not report.get("accepted") or not report.get("files"):
        return False
    topology = directory / "topol.top"
    closure = inspect_topology_bundle(topology)
    if not closure["accepted"] or closure["bundle_sha256"] != report.get("topology_bundle_sha256"):
        return False
    root = directory.resolve()
    for row in report["files"]:
        relative = Path(row["path"])
        target = root / relative
        if (
            relative.is_absolute() or ".." in relative.parts
            or not target.is_file() or not target.resolve().is_relative_to(root)
            or _sha256(target) != row["sha256"]
        ):
            return False
    return True
