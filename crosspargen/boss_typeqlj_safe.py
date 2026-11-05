"""Audited standalone typeQLJ entry point for BOSS 5.1 no-QM typing."""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Callable, Sequence

from rdkit import Chem

from .boss_backend import (
    BossBackendError,
    BossToolchain,
    _sha256,
    _write_json,
    map_boss_atoms_to_molecule,
    resolve_typeqlj_nonbonded,
)


def run_typeqlj_safe(
    mol_path: Path,
    pdb_path: Path,
    work_dir: Path,
    *,
    bossdir: str | Path | None = None,
    runner: Callable[..., subprocess.CompletedProcess[str]] = subprocess.run,
) -> dict[str, Any]:
    mol_path = mol_path.resolve()
    pdb_path = pdb_path.resolve()
    work_dir = work_dir.absolute()
    if not mol_path.is_file() or not pdb_path.is_file():
        raise BossBackendError("Both an explicit-H MOL and its BOSS-order PDB are required")
    if work_dir.exists() and any(work_dir.iterdir()):
        raise BossBackendError(f"Refusing to overwrite a nonempty typeQLJ work directory: {work_dir}")

    molecule = Chem.MolFromMolFile(str(mol_path), removeHs=False)
    if molecule is None or molecule.GetNumConformers() != 1:
        raise BossBackendError("Could not read one 3D molecule from the explicit-H MOL")
    if any(atom.GetAtomicNum() == 0 for atom in molecule.GetAtoms()):
        raise BossBackendError("The MOL must not contain dummy atoms")
    mapping, mapping_audit = map_boss_atoms_to_molecule(molecule, pdb_path)
    toolchain = BossToolchain.discover(bossdir)

    work_dir.mkdir(parents=True, exist_ok=True)
    input_pdb = work_dir / "input.pdb"
    shutil.copy2(pdb_path, input_pdb)
    command = [str(toolchain.typeqlj)]
    completed = runner(
        command,
        cwd=work_dir,
        input="input.pdb\nN\n",
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )
    (work_dir / "typeqlj.stdout").write_text(completed.stdout or "", encoding="utf-8")
    (work_dir / "typeqlj.stderr").write_text(completed.stderr or "", encoding="utf-8")
    audit = {
        "policy": "boss_typeqlj_safe_contextual_v2",
        "input_mol": str(mol_path),
        "input_mol_sha256": _sha256(mol_path),
        "input_pdb": str(pdb_path),
        "input_pdb_sha256": _sha256(pdb_path),
        "bossdir": str(toolchain.root),
        "typeqlj_sha256": _sha256(toolchain.typeqlj),
        "oplsaa_par_sha256": _sha256(toolchain.oplsaa_par),
        "command": command,
        "qm_charges_requested": False,
        "returncode": completed.returncode,
        "atom_mapping": mapping_audit,
        "accepted": False,
    }
    try:
        if completed.returncode != 0:
            raise BossBackendError(f"typeQLJ exited with code {completed.returncode}")
        raw = work_dir / "typ.out"
        if not raw.is_file():
            raise BossBackendError("typeQLJ did not produce typ.out")
        resolution = resolve_typeqlj_nonbonded(
            molecule,
            mapping,
            raw,
            work_dir / "typeqlj_resolved.out",
            work_dir / "typeqlj_resolution_audit.json",
            toolchain.oplsaa_par,
        )
        audit.update(
            {
                "raw_typeqlj_sha256": _sha256(raw),
                "resolved_typeqlj_sha256": resolution["resolved_typeqlj_sha256"],
                "repairs": resolution["repairs"],
                "typing_corrections": resolution["typing_corrections"],
                "matched_phthalimide_motif_count": resolution["matched_phthalimide_motif_count"],
                "typing_policy": resolution["typing_policy"],
                "accepted": True,
            }
        )
    except Exception as exc:
        audit["failure"] = f"{type(exc).__name__}: {exc}"
        _write_json(work_dir / "typeqlj_safe_audit.json", audit)
        raise
    _write_json(work_dir / "typeqlj_safe_audit.json", audit)
    return audit


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mol", required=True, type=Path, help="Explicit-H 3D MOL")
    parser.add_argument("--pdb", required=True, type=Path, help="Matching BOSS-order PDB")
    parser.add_argument("--out-dir", required=True, type=Path, help="Empty output directory")
    parser.add_argument("--bossdir", help="BOSS 5.1 installation; defaults to BOSSdir")
    args = parser.parse_args(argv)
    try:
        audit = run_typeqlj_safe(
            args.mol, args.pdb, args.out_dir, bossdir=args.bossdir
        )
    except (BossBackendError, OSError, ValueError) as exc:
        print(f"typeQLJ safe typing failed: {exc}", file=sys.stderr)
        return 2
    print(json.dumps({"accepted": True, "audit": str(args.out_dir / "typeqlj_safe_audit.json"), "repairs": len(audit["repairs"])}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
