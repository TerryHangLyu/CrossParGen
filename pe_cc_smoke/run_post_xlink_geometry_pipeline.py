#!/usr/bin/env python3
"""Run post-crosslink geometry cleanup and final QC for one 20260702 sample."""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
import sys
from collections import deque
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


@dataclass(frozen=True)
class TopAtom:
    atom_id: int
    residue_id: int
    residue: str
    atom: str


MICROSTEP_MDP = """; Very conservative 3D-PBC minimization for preserving repaired geometry.
integrator        = steep
emtol             = 500.0
emstep            = 0.0002
nsteps            = 300000

nstxout_compressed = 1000
nstvout            = 0
nstfout            = 0
nstenergy          = 1000
nstlog             = 1000

nstlist           = 1
cutoff-scheme     = Verlet
rlist             = 1.5
rcoulomb          = 1.2
rvdw              = 1.2
rvdw-switch       = 0.9
vdw-modifier      = Potential-shift-Verlet
DispCorr          = EnerPres

pbc                   = xyz
coulombtype           = PME
periodic_molecules    = yes
"""


def cpu_bound_command(cmd: list[str]) -> list[str]:
    cpuset = os.environ.get("XPOLY_CPUSET", "").strip()
    if not cpuset or cmd[:2] == ["taskset", "-c"]:
        return cmd
    return ["taskset", "-c", cpuset] + cmd


def run(cmd: list[str], cwd: Path, log: str | None = None, allow_fail: bool = False) -> subprocess.CompletedProcess[str]:
    run_cmd = cpu_bound_command(cmd)
    print("RUN", " ".join(run_cmd), flush=True)
    if log:
        with (cwd / log).open("w", encoding="utf-8") as handle:
            proc = subprocess.run(run_cmd, cwd=cwd, text=True, stdout=handle, stderr=subprocess.STDOUT)
    else:
        proc = subprocess.run(run_cmd, cwd=cwd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        print(proc.stdout, end="", flush=True)
    if proc.returncode and not allow_fail:
        raise SystemExit(f"command failed with returncode={proc.returncode}: {' '.join(run_cmd)}")
    return proc


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def parse_top_atoms_bonds(path: Path) -> tuple[dict[int, TopAtom], list[tuple[int, int]]]:
    atoms: dict[int, TopAtom] = {}
    bonds: list[tuple[int, int]] = []
    section = None
    with path.open(encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            line = raw.split(";", 1)[0].strip()
            if not line:
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]").strip()
                continue
            parts = line.split()
            if section == "atoms" and len(parts) >= 5:
                atom_id = int(parts[0])
                atoms[atom_id] = TopAtom(
                    atom_id=atom_id,
                    residue_id=int(parts[2]),
                    residue=parts[3],
                    atom=parts[4],
                )
            elif section == "bonds" and len(parts) >= 2:
                try:
                    bonds.append((int(parts[0]), int(parts[1])))
                except ValueError:
                    continue
    return atoms, bonds


def freeze_residue_neighborhood_from_qc(
    workdir: Path,
    qc_csv: str,
    max_seed_bonds: int = 12,
    min_abs_delta_a: float = 0.22,
    depth: int = 2,
) -> tuple[list[int], list[int]]:
    atoms, bonds = parse_top_atoms_bonds(workdir / "topol.top")
    graph: dict[int, set[int]] = {}
    for ai, aj in bonds:
        graph.setdefault(ai, set()).add(aj)
        graph.setdefault(aj, set()).add(ai)

    seed_atoms: set[int] = set()
    with (workdir / qc_csv).open(encoding="utf-8", errors="ignore") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            try:
                abs_delta = float(row["abs_delta_a"])
                ai = int(row["atom_i"])
                aj = int(row["atom_j"])
            except (KeyError, TypeError, ValueError):
                continue
            if abs_delta < min_abs_delta_a:
                continue
            seed_atoms.update((ai, aj))
            if len(seed_atoms) >= max_seed_bonds * 2:
                break

    if not seed_atoms:
        return [], []

    visited = set(seed_atoms)
    queue: deque[tuple[int, int]] = deque((atom_id, 0) for atom_id in seed_atoms)
    while queue:
        atom_id, level = queue.popleft()
        if level >= depth:
            continue
        for neighbor in graph.get(atom_id, set()):
            if neighbor not in visited:
                visited.add(neighbor)
                queue.append((neighbor, level + 1))

    residue_ids = sorted({atoms[a].residue_id for a in visited if a in atoms})
    freeze_atoms = sorted(a for a, atom in atoms.items() if atom.residue_id in residue_ids)
    return residue_ids, freeze_atoms


def write_freeze_index(workdir: Path, index_name: str, freeze_atoms: list[int]) -> None:
    atoms, _ = parse_top_atoms_bonds(workdir / "topol.top")
    all_atoms = sorted(atoms)

    def block(name: str, values: list[int]) -> str:
        lines = [f"[ {name} ]"]
        for start in range(0, len(values), 15):
            lines.append("".join(f"{value:6d}" for value in values[start : start + 15]))
        return "\n".join(lines)

    (workdir / index_name).write_text(
        block("System", all_atoms) + "\n" + block("freeze_local", freeze_atoms) + "\n",
        encoding="utf-8",
    )


def write_frozen_microstep_mdp(workdir: Path, mdp_name: str) -> None:
    mdp = MICROSTEP_MDP.replace(
        "nsteps            = 300000",
        "nsteps            = 300000\nfreezegrps        = freeze_local\nfreezedim         = Y Y Y",
    )
    (workdir / mdp_name).write_text(mdp, encoding="utf-8")


def bond_qc(workdir: Path, gro: str, prefix: str) -> dict:
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "bond_length_param_qc.py"),
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--out",
            f"{prefix}_bond_param_qc.csv",
            "--summary",
            f"{prefix}_bond_param_qc.json",
        ],
        workdir,
        allow_fail=True,
    )
    return read_json(workdir / f"{prefix}_bond_param_qc.json")


def detect(workdir: Path, gro: str, prefix: str, jobs: int) -> dict:
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "geometry_untangle.py"),
            "detect",
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--auto-rings",
            "--bond-scope",
            "all",
            "--long-bond-a",
            "2.0",
            "--min-segment-t",
            "0.15",
            "--max-segment-t",
            "0.85",
            "--edge-tol-a",
            "0.03",
            "--jobs",
            str(jobs),
            "--out",
            f"{prefix}_detect_all.tsv",
            "--summary",
            f"{prefix}_detect_all.json",
        ],
        workdir,
    )
    return read_json(workdir / f"{prefix}_detect_all.json")


def bond_repair(
    workdir: Path,
    gro: str,
    prefix: str,
    max_step_a: float,
    max_bonds: int,
    target_delta_a: float,
    threshold_a: float = 0.25,
    max_cycles: int = 200,
    same_residue_depth: int = 3,
    cross_residue_depth: int = 2,
    atom_depth_cross: int = 2,
    decay: float = 0.7,
    target_signed_delta_a: float | None = None,
    positive_only: bool = False,
    negative_only: bool = False,
) -> str:
    out = f"{prefix}.gro"
    cmd = [
        sys.executable,
        str(ROOT / "pe_cc_smoke" / "relieve_bond_param_deviations.py"),
        "--workdir",
        ".",
        "--gro",
        gro,
        "--top",
        "topol.top",
        "--out",
        out,
        "--summary",
        f"{prefix}_summary.json",
        "--cycles-csv",
        f"{prefix}_cycles.csv",
        "--threshold-a",
        str(threshold_a),
        "--target-delta-a",
        str(target_delta_a),
        "--max-step-a",
        str(max_step_a),
        "--max-cycles",
        str(max_cycles),
        "--max-bonds-per-cycle",
        str(max_bonds),
        "--same-residue-depth",
        str(same_residue_depth),
        "--cross-residue-depth",
        str(cross_residue_depth),
        "--atom-depth-cross",
        str(atom_depth_cross),
        "--decay",
        str(decay),
    ]
    if target_signed_delta_a is not None:
        cmd.extend(["--target-signed-delta-a", str(target_signed_delta_a)])
    if positive_only:
        cmd.append("--positive-only")
    if negative_only:
        cmd.append("--negative-only")
    run(
        cmd,
        workdir,
        allow_fail=True,
    )
    return out


def cleanup_loop(
    workdir: Path,
    gro: str,
    prefix: str,
    jobs: int,
    outer_cycles: int,
    untangle_cycles: int,
    margin_a: float,
    max_step_a: float,
    clash_step_a: float,
    neighbor_depth: int = 2,
) -> str:
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "crosslink_geometry_cleanup_loop.py"),
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--prefix",
            prefix,
            "--summary",
            f"{prefix}_summary.json",
            "--jobs",
            str(jobs),
            "--outer-cycles",
            str(outer_cycles),
            "--untangle-cycles",
            str(untangle_cycles),
            "--margin-a",
            str(margin_a),
            "--max-step-a",
            str(max_step_a),
            "--neighbor-depth",
            str(neighbor_depth),
            "--rigid-resnames",
            "2C5,2CD,2CU,CL",
            "--clash-cutoff-a",
            "0.5",
            "--clash-max-step-a",
            str(clash_step_a),
            "--clash-cycles",
            "20",
            "--max-clashes-per-cycle",
            "20",
            "--exclude-depth",
            "2",
        ],
        workdir,
    )
    return read_json(workdir / f"{prefix}_summary.json")["final_gro"]


def targeted_untangle(workdir: Path, gro: str, prefix: str, jobs: int) -> str:
    return targeted_untangle_mode(
        workdir,
        gro,
        prefix,
        jobs,
        mode="local",
        max_cycles=8,
        margin_a=0.5,
        max_step_a=0.35,
        neighbor_depth=2,
    )


def targeted_untangle_mode(
    workdir: Path,
    gro: str,
    prefix: str,
    jobs: int,
    mode: str,
    max_cycles: int,
    margin_a: float,
    max_step_a: float,
    neighbor_depth: int,
) -> str:
    out = f"{prefix}_untangled.gro"
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "geometry_untangle.py"),
            "untangle",
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--auto-rings",
            "--bond-scope",
            "all",
            "--long-bond-a",
            "2.0",
            "--min-segment-t",
            "0.15",
            "--max-segment-t",
            "0.85",
            "--edge-tol-a",
            "0.03",
            "--jobs",
            str(jobs),
            "--max-cycles",
            str(max_cycles),
            "--margin-a",
            str(margin_a),
            "--max-step-a",
            str(max_step_a),
            "--neighbor-depth",
            str(neighbor_depth),
            "--move-mode",
            mode,
            "--rigid-resnames",
            "2C5,2CD,2CU,CL",
            "--out",
            out,
            "--summary",
            f"{prefix}_untangle.json",
            "--cycles-tsv",
            f"{prefix}_untangle_cycles.tsv",
            "--report-prefix",
            f"{prefix}_untangle_detect",
            "--out-prefix",
            f"{prefix}_untangled",
        ],
        workdir,
    )
    repaired = f"{prefix}_untangled_repaired.gro"
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "repair_bonded_images.py"),
            "--workdir",
            ".",
            "--gro",
            out,
            "--top",
            "topol.top",
            "--out",
            repaired,
            "--summary",
            f"{prefix}_untangled_repair.json",
            "--warn-a",
            "3.0",
        ],
        workdir,
    )
    return repaired


def untangle_only_mode(
    workdir: Path,
    gro: str,
    prefix: str,
    jobs: int,
    mode: str,
    max_cycles: int,
    margin_a: float,
    max_step_a: float,
    neighbor_depth: int,
) -> str:
    out = f"{prefix}.gro"
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "geometry_untangle.py"),
            "untangle",
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--auto-rings",
            "--bond-scope",
            "all",
            "--long-bond-a",
            "2.0",
            "--min-segment-t",
            "0.15",
            "--max-segment-t",
            "0.85",
            "--edge-tol-a",
            "0.03",
            "--jobs",
            str(jobs),
            "--max-cycles",
            str(max_cycles),
            "--margin-a",
            str(margin_a),
            "--max-step-a",
            str(max_step_a),
            "--neighbor-depth",
            str(neighbor_depth),
            "--move-mode",
            mode,
            "--rigid-resnames",
            "2C5,2CD,2CU,CL",
            "--out",
            out,
            "--summary",
            f"{prefix}_untangle.json",
            "--cycles-tsv",
            f"{prefix}_untangle_cycles.tsv",
            "--report-prefix",
            f"{prefix}_untangle_detect",
            "--out-prefix",
            f"{prefix}_untangled",
        ],
        workdir,
    )
    return out


def ensure_mdp(workdir: Path, filename: str) -> None:
    target = workdir / filename
    if target.exists():
        return
    if filename == "opt_xyz_microstep.mdp":
        target.write_text(MICROSTEP_MDP, encoding="utf-8")
        return
    source = ROOT / "xlink120_parallel_cleanup_20260703" / "sample_00" / filename
    if source.exists():
        target.write_text(source.read_text(encoding="utf-8"), encoding="utf-8")


def run_lbfgs(
    workdir: Path,
    gro: str,
    deffnm: str,
    ntomp: int,
    allow_fail: bool = False,
    mdp: str = "opt_2D_lbfgs.mdp",
) -> tuple[str, dict]:
    ensure_mdp(workdir, mdp)
    grompp = run(
        [
            "gmx",
            "grompp",
            "-f",
            mdp,
            "-c",
            gro,
            "-p",
            "topol.top",
            "-o",
            f"{deffnm}.tpr",
            "-maxwarn",
            "3",
        ],
        workdir,
        log=f"{deffnm}.grompp.log",
        allow_fail=allow_fail,
    )
    if grompp.returncode:
        return f"{deffnm}.gro", {"lbfgs_ok": False, "maximum_force": None, "grompp_returncode": grompp.returncode, "mdp": mdp}
    mdrun = run(
        [
            "gmx",
            "mdrun",
            "-ntmpi",
            "1",
            "-ntomp",
            str(ntomp),
            "-pin",
            "off",
            "-rdd",
            "1.0",
            "-deffnm",
            deffnm,
            "-v",
        ],
        workdir,
        log=f"{deffnm}.mdrun.stdout",
        allow_fail=allow_fail,
    )
    log_path = workdir / f"{deffnm}.log"
    if not log_path.exists():
        return f"{deffnm}.gro", {"lbfgs_ok": False, "maximum_force": None, "mdrun_returncode": mdrun.returncode, "mdp": mdp}
    text = log_path.read_text(encoding="utf-8", errors="replace")
    max_force = None
    match = re.search(r"Maximum force\s+=\s+([0-9.eE+-]+)", text)
    if match:
        max_force = float(match.group(1))
    ok = (
        "Fatal error" not in text
        and "not finite" not in text
        and "Maximum force     =            inf" not in text
        and max_force is not None
        and max_force < 500.0
        and mdrun.returncode == 0
    )
    return f"{deffnm}.gro", {"lbfgs_ok": ok, "maximum_force": max_force, "mdrun_returncode": mdrun.returncode, "mdp": mdp}


def run_frozen_local_min(
    workdir: Path,
    gro: str,
    deffnm: str,
    ntomp: int,
    source_qc_csv: str,
) -> tuple[str, dict]:
    residue_ids, freeze_atoms = freeze_residue_neighborhood_from_qc(workdir, source_qc_csv)
    if not freeze_atoms:
        return f"{deffnm}.gro", {
            "lbfgs_ok": False,
            "maximum_force": None,
            "mdp": None,
            "method": "frozen_local_microstep",
            "message": "no freeze atoms selected",
        }
    top_atoms, top_bonds = parse_top_atoms_bonds(workdir / "topol.top")
    graph: dict[int, set[int]] = {}
    for ai, aj in top_bonds:
        graph.setdefault(ai, set()).add(aj)
        graph.setdefault(aj, set()).add(ai)

    history: list[dict] = []
    current_residue_ids = set(residue_ids)
    final_summary: dict | None = None
    final_gro = f"{deffnm}.gro"

    for attempt in range(1, 5):
        freeze_atoms = sorted(a for a, atom in top_atoms.items() if atom.residue_id in current_residue_ids)
        run_name = deffnm if attempt == 1 else f"{deffnm}_expand{attempt}"
        index_name = f"{run_name}.ndx"
        mdp_name = f"{run_name}.mdp"
        write_freeze_index(workdir, index_name, freeze_atoms)
        write_frozen_microstep_mdp(workdir, mdp_name)
        grompp = run(
            [
                "gmx",
                "grompp",
                "-f",
                mdp_name,
                "-c",
                gro,
                "-p",
                "topol.top",
                "-n",
                index_name,
                "-o",
                f"{run_name}.tpr",
                "-maxwarn",
                "3",
            ],
            workdir,
            log=f"{run_name}.grompp.log",
            allow_fail=True,
        )
        if grompp.returncode:
            final_summary = {
                "lbfgs_ok": False,
                "maximum_force": None,
                "grompp_returncode": grompp.returncode,
                "mdp": mdp_name,
                "method": "frozen_local_microstep",
                "freeze_residue_ids": sorted(current_residue_ids),
                "freeze_atom_count": len(freeze_atoms),
                "source_qc_csv": source_qc_csv,
                "history": history,
            }
            final_gro = f"{run_name}.gro"
            break
        mdrun = run(
            [
                "gmx",
                "mdrun",
                "-ntmpi",
                "1",
                "-ntomp",
                str(ntomp),
                "-pin",
                "off",
                "-rdd",
                "1.0",
                "-deffnm",
                run_name,
                "-s",
                f"{run_name}.tpr",
            ],
            workdir,
            log=f"{run_name}.mdrun.stdout",
            allow_fail=True,
        )
        log_path = workdir / f"{run_name}.log"
        text = log_path.read_text(encoding="utf-8", errors="replace") if log_path.exists() else ""
        max_force = None
        max_atom = None
        match = re.search(r"Maximum force\s+=\s+([0-9.eE+-]+)\s+on atom\s+(\d+)", text)
        if match:
            max_force = float(match.group(1))
            max_atom = int(match.group(2))
        ok = (
            "Fatal error" not in text
            and "not finite" not in text
            and "Maximum force     =            inf" not in text
            and max_force is not None
            and max_force < 500.0
            and mdrun.returncode == 0
        )
        step_summary = {
            "attempt": attempt,
            "deffnm": run_name,
            "maximum_force": max_force,
            "max_force_atom": max_atom,
            "freeze_residue_ids": sorted(current_residue_ids),
            "freeze_atom_count": len(freeze_atoms),
            "ok": ok,
        }
        history.append(step_summary)
        final_gro = f"{run_name}.gro"
        final_summary = {
            "lbfgs_ok": ok,
            "maximum_force": max_force,
            "mdrun_returncode": mdrun.returncode,
            "mdp": mdp_name,
            "method": "frozen_local_microstep",
            "freeze_residue_ids": sorted(current_residue_ids),
            "freeze_atom_count": len(freeze_atoms),
            "source_qc_csv": source_qc_csv,
            "history": history,
        }
        if ok:
            break
        if max_atom not in top_atoms or top_atoms[max_atom].residue == "CL":
            break
        before = set(current_residue_ids)
        queue: deque[tuple[int, int]] = deque([(max_atom, 0)])
        seen: set[int] = set()
        while queue:
            atom_id, level = queue.popleft()
            if atom_id in seen or level > 2:
                continue
            seen.add(atom_id)
            if atom_id in top_atoms:
                current_residue_ids.add(top_atoms[atom_id].residue_id)
            if level == 2:
                continue
            for neighbor in graph.get(atom_id, set()):
                queue.append((neighbor, level + 1))
        if current_residue_ids == before:
            break

    return final_gro, final_summary or {
        "lbfgs_ok": False,
        "maximum_force": None,
        "mdp": None,
        "method": "frozen_local_microstep",
        "message": "frozen minimization did not run",
    }


def final_qc(workdir: Path, gro: str, prefix: str, jobs: int) -> dict:
    bond = bond_qc(workdir, gro, prefix)
    det = detect(workdir, gro, prefix, jobs)
    return {
        "gro": gro,
        "bond": bond,
        "detect": det,
        "accepted_geometry": (
            bond["missing_param_count"] == 0
            and bond["fail_count"] == 0
            and det["piercing_count"] == 0
        ),
    }


def geometry_score(item: dict) -> tuple[float, float, float, float]:
    bond = item.get("bond", {})
    det = item.get("detect", {})
    return (
        float(bond.get("fail_count", 10**9)),
        float(det.get("piercing_count", 10**9)),
        float(bond.get("max_abs_delta_a", 10**9)),
        float(bond.get("warn_count", 10**9)),
    )


def try_unfrozen_stable_endpoint(
    workdir: Path,
    gro: str,
    prefix: str,
    jobs: int,
    ntomp: int,
) -> dict:
    probe_gro, probe_min = run_lbfgs(
        workdir,
        gro,
        prefix,
        ntomp,
        allow_fail=True,
    )
    if not (workdir / probe_gro).exists():
        return {
            "candidate": prefix,
            "gro": probe_gro,
            "lbfgs": probe_min,
            "accepted": False,
        }
    probe_qc = final_qc(workdir, probe_gro, prefix, jobs)
    return {
        "candidate": prefix,
        "gro": probe_gro,
        "lbfgs": probe_min,
        "bond": probe_qc["bond"],
        "detect": probe_qc["detect"],
        "accepted": (
            probe_min["lbfgs_ok"]
            and probe_qc["bond"]["missing_param_count"] == 0
            and probe_qc["bond"]["fail_count"] == 0
            and probe_qc["detect"]["piercing_count"] == 0
        ),
    }


def clash_relief(
    workdir: Path,
    gro: str,
    prefix: str,
    cutoff_a: float,
    max_step_a: float,
    max_cycles: int,
    max_clashes: int,
) -> tuple[str, dict]:
    out = f"{prefix}.gro"
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "relieve_clashes.py"),
            "--workdir",
            ".",
            "--gro",
            gro,
            "--top",
            "topol.top",
            "--out",
            out,
            "--summary",
            f"{prefix}.json",
            "--cycles-tsv",
            f"{prefix}.tsv",
            "--cutoff-a",
            str(cutoff_a),
            "--max-step-a",
            str(max_step_a),
            "--max-cycles",
            str(max_cycles),
            "--max-clashes-per-cycle",
            str(max_clashes),
            "--exclude-depth",
            "2",
            "--include-same-residue-h",
            "--atomwise-h",
            "--report",
            f"{prefix}.report.tsv",
        ],
        workdir,
        allow_fail=True,
    )
    summary_path = workdir / f"{prefix}.json"
    summary = read_json(summary_path) if summary_path.exists() else {}
    return out, summary


def clash_probe(workdir: Path, gro: str, prefix: str, cutoff_a: float = 0.4) -> dict:
    _, summary = clash_relief(
        workdir,
        gro,
        prefix,
        cutoff_a=cutoff_a,
        max_step_a=0.01,
        max_cycles=0,
        max_clashes=1,
    )
    return summary


def smoke_source_item(workdir: Path, gro: str, prefix: str, jobs: int) -> dict | None:
    if not gro or not (workdir / gro).exists():
        return None
    qc = final_qc(workdir, gro, prefix, jobs)
    return {
        "index": 0,
        "candidate_source": gro,
        "candidate": prefix,
        "gro": gro,
        "bond": qc["bond"],
        "detect": qc["detect"],
        "clash02": clash_probe(workdir, gro, f"{prefix}_clash02_probe", cutoff_a=0.2),
        "clash04": clash_probe(workdir, gro, f"{prefix}_clash04_probe", cutoff_a=0.4),
        "accepted_geometry": qc["accepted_geometry"],
    }


def endpoint_candidate_score(item: dict) -> tuple[float, float, float, float, float, float, float, float]:
    bond = item.get("bond", {})
    det = item.get("detect", {})
    clash02 = item.get("clash02", {})
    clash04 = item.get("clash04", {})
    return (
        float(bond.get("missing_param_count", 10**9)),
        float(bond.get("fail_count", 10**9)),
        float(det.get("piercing_count", 10**9)),
        float(bond.get("warn_count", 10**9)),
        float(bond.get("max_abs_delta_a", 10**9)),
        float(clash02.get("initial_clash_count", 10**9)),
        float(clash04.get("initial_clash_count", 10**9)),
        -float(clash04.get("final_min_distance_A", -1.0)),
    )


def record_endpoint_preconditioned(
    workdir: Path,
    gro: str,
    prefix: str,
    jobs: int,
    records: list[dict],
) -> dict:
    qc = final_qc(workdir, gro, prefix, jobs)
    clash04 = clash_probe(workdir, gro, f"{prefix}_clash04_probe", cutoff_a=0.4)
    item = {
        "candidate": prefix,
        "gro": gro,
        "bond": qc["bond"],
        "detect": qc["detect"],
        "clash04": clash04,
        "accepted_geometry": qc["accepted_geometry"],
    }
    records.append(item)
    return item


def precondition_endpoint_geometries(
    workdir: Path,
    source_gro: str,
    prefix: str,
    jobs: int,
) -> list[dict]:
    """Generate QC-clean geometry variants before an ordinary unfrozen EM probe."""
    records: list[dict] = []

    source_item = record_endpoint_preconditioned(workdir, source_gro, f"{prefix}_source", jobs, records)
    if not source_item["accepted_geometry"]:
        return records

    for cutoff_a, step_a, cycles, max_clashes in [
        (0.25, 0.012, 60, 30),
        (0.40, 0.020, 60, 30),
    ]:
        tag = str(cutoff_a).replace(".", "p")
        clash_gro, _ = clash_relief(
            workdir,
            source_gro,
            f"{prefix}_clash{tag}",
            cutoff_a=cutoff_a,
            max_step_a=step_a,
            max_cycles=cycles,
            max_clashes=max_clashes,
        )
        clash_item = record_endpoint_preconditioned(
            workdir,
            clash_gro,
            f"{prefix}_clash{tag}_qc",
            jobs,
            records,
        )
        if clash_item["accepted_geometry"]:
            continue
        if (
            clash_item["bond"]["missing_param_count"] == 0
            and clash_item["bond"]["fail_count"] == 0
            and 0 < clash_item["detect"]["piercing_count"] <= 8
        ):
            untangled = untangle_only_mode(
                workdir,
                clash_gro,
                f"{prefix}_clash{tag}_localunt",
                jobs,
                mode="local",
                max_cycles=8,
                margin_a=0.16 if cutoff_a >= 0.4 else 0.10,
                max_step_a=0.06 if cutoff_a >= 0.4 else 0.04,
                neighbor_depth=2,
            )
            record_endpoint_preconditioned(
                workdir,
                untangled,
                f"{prefix}_clash{tag}_localunt_qc",
                jobs,
                records,
            )

    accepted = [item for item in records if item["accepted_geometry"]]
    return sorted(accepted, key=endpoint_candidate_score) + [
        item for item in records if not item["accepted_geometry"]
    ]


def post_min_cleanup_rescue(
    workdir: Path,
    start_gro: str,
    prefix: str,
    jobs: int,
    ntomp: int,
    max_rounds: int = 4,
) -> dict:
    attempts: list[dict] = []
    best: dict | None = None
    current = start_gro

    for round_id in range(1, max_rounds + 1):
        current = bond_repair(
            workdir,
            current,
            f"{prefix}_bond{round_id}",
            max_step_a=0.05,
            max_bonds=60,
            target_delta_a=0.04,
            threshold_a=0.15,
            max_cycles=300,
            same_residue_depth=3,
            cross_residue_depth=1,
            atom_depth_cross=1,
            decay=0.55,
        )
        bond_qc_item = final_qc(workdir, current, f"{prefix}_bond{round_id}", jobs)
        attempts.append({"stage": f"bond{round_id}", **bond_qc_item, "accepted": False})
        if best is None or geometry_score(bond_qc_item) < geometry_score(best):
            best = {"candidate": f"{prefix}_bond{round_id}", **bond_qc_item, "accepted": False}
        if bond_qc_item["accepted_geometry"]:
            stable = try_unfrozen_stable_endpoint(
                workdir,
                current,
                f"{prefix}_bond{round_id}_unfrozen",
                jobs,
                ntomp,
            )
            attempts.append({"stage": f"bond{round_id}_unfrozen", **stable})
            if best is None or ("bond" in stable and geometry_score(stable) < geometry_score(best)):
                best = stable
            if stable["accepted"]:
                return {"attempts": attempts, "best": stable, "accepted": True}

        if bond_qc_item["detect"]["piercing_count"] > 0:
            current = untangle_only_mode(
                workdir,
                current,
                f"{prefix}_ringunt{round_id}",
                jobs,
                mode="ring-residue",
                max_cycles=8,
                margin_a=0.35,
                max_step_a=0.35,
                neighbor_depth=1,
            )
            ring_qc = final_qc(workdir, current, f"{prefix}_ringunt{round_id}", jobs)
            attempts.append({"stage": f"ringunt{round_id}", **ring_qc, "accepted": False})
            if best is None or geometry_score(ring_qc) < geometry_score(best):
                best = {"candidate": f"{prefix}_ringunt{round_id}", **ring_qc, "accepted": False}
            if ring_qc["accepted_geometry"]:
                stable = try_unfrozen_stable_endpoint(
                    workdir,
                    current,
                    f"{prefix}_ringunt{round_id}_unfrozen",
                    jobs,
                    ntomp,
                )
                attempts.append({"stage": f"ringunt{round_id}_unfrozen", **stable})
                if best is None or ("bond" in stable and geometry_score(stable) < geometry_score(best)):
                    best = stable
                if stable["accepted"]:
                    return {"attempts": attempts, "best": stable, "accepted": True}

        if attempts[-1]["detect"]["piercing_count"] > 0:
            current = untangle_only_mode(
                workdir,
                current,
                f"{prefix}_localunt{round_id}",
                jobs,
                mode="local",
                max_cycles=8,
                margin_a=0.3,
                max_step_a=0.25,
                neighbor_depth=2,
            )
            local_qc = final_qc(workdir, current, f"{prefix}_localunt{round_id}", jobs)
            attempts.append({"stage": f"localunt{round_id}", **local_qc, "accepted": False})
            if best is None or geometry_score(local_qc) < geometry_score(best):
                best = {"candidate": f"{prefix}_localunt{round_id}", **local_qc, "accepted": False}
            if local_qc["accepted_geometry"]:
                stable = try_unfrozen_stable_endpoint(
                    workdir,
                    current,
                    f"{prefix}_localunt{round_id}_unfrozen",
                    jobs,
                    ntomp,
                )
                attempts.append({"stage": f"localunt{round_id}_unfrozen", **stable})
                if best is None or ("bond" in stable and geometry_score(stable) < geometry_score(best)):
                    best = stable
                if stable["accepted"]:
                    return {"attempts": attempts, "best": stable, "accepted": True}

        current = bond_repair(
            workdir,
            current,
            f"{prefix}_tailbond{round_id}",
            max_step_a=0.03,
            max_bonds=40,
            target_delta_a=0.06,
            threshold_a=0.18,
            max_cycles=120,
            same_residue_depth=3,
            cross_residue_depth=1,
            atom_depth_cross=1,
            decay=0.55,
        )
        current = bond_repair(
            workdir,
            current,
            f"{prefix}_polishbond{round_id}",
            max_step_a=0.02,
            max_bonds=120,
            target_delta_a=0.02,
            threshold_a=0.08,
            max_cycles=200,
            same_residue_depth=3,
            cross_residue_depth=1,
            atom_depth_cross=1,
            decay=0.5,
        )
        current = bond_repair(
            workdir,
            current,
            f"{prefix}_prebias{round_id}",
            max_step_a=0.015,
            max_bonds=80,
            target_delta_a=0.02,
            threshold_a=0.05,
            max_cycles=160,
            same_residue_depth=3,
            cross_residue_depth=1,
            atom_depth_cross=1,
            decay=0.5,
            target_signed_delta_a=-0.04,
            positive_only=True,
        )
        pre_qc = final_qc(workdir, current, f"{prefix}_prebias{round_id}", jobs)
        attempts.append({"stage": f"prebias{round_id}", **pre_qc, "accepted": False})
        if best is None or geometry_score(pre_qc) < geometry_score(best):
            best = {"candidate": f"{prefix}_prebias{round_id}", **pre_qc, "accepted": False}
        if (
            not pre_qc["accepted_geometry"]
            and pre_qc["bond"]["missing_param_count"] == 0
            and pre_qc["bond"]["fail_count"] == 0
            and pre_qc["detect"]["piercing_count"] > 0
        ):
            current = untangle_only_mode(
                workdir,
                current,
                f"{prefix}_prelocalunt{round_id}",
                jobs,
                mode="local",
                max_cycles=8,
                margin_a=0.3,
                max_step_a=0.25,
                neighbor_depth=2,
            )
            prelocal_qc = final_qc(workdir, current, f"{prefix}_prelocalunt{round_id}", jobs)
            attempts.append({"stage": f"prelocalunt{round_id}", **prelocal_qc, "accepted": False})
            if best is None or geometry_score(prelocal_qc) < geometry_score(best):
                best = {"candidate": f"{prefix}_prelocalunt{round_id}", **prelocal_qc, "accepted": False}
            pre_qc = prelocal_qc
        if not pre_qc["accepted_geometry"]:
            continue

        min_gro, min_summary = run_lbfgs(
            workdir,
            current,
            f"{prefix}_micro{round_id}",
            ntomp,
            allow_fail=True,
            mdp="opt_xyz_microstep.mdp",
        )
        if not (workdir / min_gro).exists():
            attempts.append({"stage": f"micro{round_id}", "gro": min_gro, "lbfgs": min_summary, "accepted": False})
            continue

        min_qc = final_qc(workdir, min_gro, f"{prefix}_micro{round_id}", jobs)
        accepted = (
            min_summary["lbfgs_ok"]
            and min_qc["bond"]["missing_param_count"] == 0
            and min_qc["bond"]["fail_count"] == 0
            and min_qc["detect"]["piercing_count"] == 0
        )
        attempt = {
            "stage": f"micro{round_id}",
            "candidate": f"{prefix}_micro{round_id}",
            "gro": min_gro,
            "lbfgs": min_summary,
            "bond": min_qc["bond"],
            "detect": min_qc["detect"],
            "accepted": accepted,
        }
        attempts.append(attempt)
        if best is None or geometry_score(attempt) < geometry_score(best):
            best = attempt
        if accepted:
            return {"attempts": attempts, "best": attempt, "accepted": True}

        if min_summary["lbfgs_ok"]:
            premin_frozen_gro, premin_frozen_min = run_frozen_local_min(
                workdir,
                current,
                f"{prefix}_preminfrozen{round_id}",
                ntomp,
                source_qc_csv=f"{prefix}_micro{round_id}_bond_param_qc.csv",
            )
            if (workdir / premin_frozen_gro).exists():
                premin_frozen_qc = final_qc(
                    workdir,
                    premin_frozen_gro,
                    f"{prefix}_preminfrozen{round_id}",
                    jobs,
                )
                premin_frozen_accepted = (
                    premin_frozen_min["lbfgs_ok"]
                    and premin_frozen_qc["bond"]["missing_param_count"] == 0
                    and premin_frozen_qc["bond"]["fail_count"] == 0
                    and premin_frozen_qc["detect"]["piercing_count"] == 0
                )
                premin_frozen_attempt = {
                    "stage": f"preminfrozen{round_id}",
                    "candidate": f"{prefix}_preminfrozen{round_id}",
                    "gro": premin_frozen_gro,
                    "lbfgs": premin_frozen_min,
                    "bond": premin_frozen_qc["bond"],
                    "detect": premin_frozen_qc["detect"],
                    "accepted": premin_frozen_accepted,
                }
                attempts.append(premin_frozen_attempt)
                if best is None or geometry_score(premin_frozen_attempt) < geometry_score(best):
                    best = premin_frozen_attempt
                if premin_frozen_accepted:
                    return {"attempts": attempts, "best": premin_frozen_attempt, "accepted": True}

        frozen_start = bond_repair(
            workdir,
            min_gro,
            f"{prefix}_frozenprep{round_id}",
            max_step_a=0.08,
            max_bonds=80,
            target_delta_a=0.04,
            threshold_a=0.22,
            max_cycles=140,
            same_residue_depth=3,
            cross_residue_depth=1,
            atom_depth_cross=1,
            decay=0.5,
        )
        frozen_start_qc = final_qc(workdir, frozen_start, f"{prefix}_frozenprep{round_id}", jobs)
        attempts.append({"stage": f"frozenprep{round_id}", **frozen_start_qc, "accepted": False})
        if best is None or geometry_score(frozen_start_qc) < geometry_score(best):
            best = {"candidate": f"{prefix}_frozenprep{round_id}", **frozen_start_qc, "accepted": False}
        if not frozen_start_qc["accepted_geometry"] and frozen_start_qc["detect"]["piercing_count"] > 0:
            frozen_start = untangle_only_mode(
                workdir,
                frozen_start,
                f"{prefix}_frozenunt{round_id}",
                jobs,
                mode="ring-residue",
                max_cycles=8,
                margin_a=0.35,
                max_step_a=0.35,
                neighbor_depth=1,
            )
            frozen_unt_qc = final_qc(workdir, frozen_start, f"{prefix}_frozenunt{round_id}", jobs)
            attempts.append({"stage": f"frozenunt{round_id}", **frozen_unt_qc, "accepted": False})
            if best is None or geometry_score(frozen_unt_qc) < geometry_score(best):
                best = {"candidate": f"{prefix}_frozenunt{round_id}", **frozen_unt_qc, "accepted": False}
            frozen_start = bond_repair(
                workdir,
                frozen_start,
                f"{prefix}_frozenuntbond{round_id}",
                max_step_a=0.08,
                max_bonds=80,
                target_delta_a=0.04,
                threshold_a=0.22,
                max_cycles=140,
                same_residue_depth=3,
                cross_residue_depth=1,
                atom_depth_cross=1,
                decay=0.5,
            )
            frozen_start_qc = final_qc(workdir, frozen_start, f"{prefix}_frozenuntbond{round_id}", jobs)
            attempts.append({"stage": f"frozenuntbond{round_id}", **frozen_start_qc, "accepted": False})
            if best is None or geometry_score(frozen_start_qc) < geometry_score(best):
                best = {"candidate": f"{prefix}_frozenuntbond{round_id}", **frozen_start_qc, "accepted": False}
        if frozen_start_qc["accepted_geometry"]:
            frozen_gro, frozen_min = run_frozen_local_min(
                workdir,
                frozen_start,
                f"{prefix}_frozen{round_id}",
                ntomp,
                source_qc_csv=f"{prefix}_micro{round_id}_bond_param_qc.csv",
            )
            if (workdir / frozen_gro).exists():
                frozen_qc = final_qc(workdir, frozen_gro, f"{prefix}_frozen{round_id}", jobs)
                frozen_accepted = (
                    frozen_min["lbfgs_ok"]
                    and frozen_qc["bond"]["missing_param_count"] == 0
                    and frozen_qc["bond"]["fail_count"] == 0
                    and frozen_qc["detect"]["piercing_count"] == 0
                )
                frozen_attempt = {
                    "stage": f"frozen{round_id}",
                    "candidate": f"{prefix}_frozen{round_id}",
                    "gro": frozen_gro,
                    "lbfgs": frozen_min,
                    "bond": frozen_qc["bond"],
                    "detect": frozen_qc["detect"],
                    "accepted": frozen_accepted,
                }
                attempts.append(frozen_attempt)
                if best is None or geometry_score(frozen_attempt) < geometry_score(best):
                    best = frozen_attempt
                if frozen_accepted:
                    return {"attempts": attempts, "best": frozen_attempt, "accepted": True}

            clash_out = f"{prefix}_frozenclash{round_id}.gro"
            run(
                [
                    sys.executable,
                    str(ROOT / "pe_cc_smoke" / "relieve_clashes.py"),
                    "--workdir",
                    ".",
                    "--gro",
                    frozen_start,
                    "--top",
                    "topol.top",
                    "--out",
                    clash_out,
                    "--summary",
                    f"{prefix}_frozenclash{round_id}.json",
                    "--cycles-tsv",
                    f"{prefix}_frozenclash{round_id}.tsv",
                    "--cutoff-a",
                    "0.7",
                    "--max-step-a",
                    "0.2",
                    "--max-cycles",
                    "20",
                    "--max-clashes-per-cycle",
                    "40",
                    "--exclude-depth",
                    "2",
                    "--include-same-residue-h",
                ],
                workdir,
                allow_fail=True,
            )
            frozen_start = bond_repair(
                workdir,
                clash_out,
                f"{prefix}_frozenclashbond{round_id}",
                max_step_a=0.06,
                max_bonds=80,
                target_delta_a=0.04,
                threshold_a=0.22,
                max_cycles=120,
                same_residue_depth=3,
                cross_residue_depth=1,
                atom_depth_cross=1,
                decay=0.5,
            )
            ion_out = f"{prefix}_frozenion{round_id}.gro"
            run(
                [
                    sys.executable,
                    str(ROOT / "pe_cc_smoke" / "relieve_mobile_ions.py"),
                    "--workdir",
                    ".",
                    "--gro",
                    frozen_start,
                    "--out",
                    ion_out,
                    "--summary",
                    f"{prefix}_frozenion{round_id}.json",
                    "--mobile-resnames",
                    "CL",
                    "--cutoff-a",
                    "3.0",
                    "--target-a",
                    "3.2",
                    "--max-step-a",
                    "0.5",
                    "--max-cycles",
                    "80",
                ],
                workdir,
                allow_fail=True,
            )
            frozen_start = ion_out
            frozen_start_qc = final_qc(workdir, frozen_start, f"{prefix}_frozenclashbond{round_id}", jobs)
            attempts.append({"stage": f"frozenclashbond{round_id}", **frozen_start_qc, "accepted": False})
            if best is None or geometry_score(frozen_start_qc) < geometry_score(best):
                best = {"candidate": f"{prefix}_frozenclashbond{round_id}", **frozen_start_qc, "accepted": False}
        if frozen_start_qc["accepted_geometry"]:
            frozen_gro, frozen_min = run_frozen_local_min(
                workdir,
                frozen_start,
                f"{prefix}_frozenclashmin{round_id}",
                ntomp,
                source_qc_csv=f"{prefix}_micro{round_id}_bond_param_qc.csv",
            )
            if (workdir / frozen_gro).exists():
                frozen_qc = final_qc(workdir, frozen_gro, f"{prefix}_frozenclashmin{round_id}", jobs)
                frozen_accepted = (
                    frozen_min["lbfgs_ok"]
                    and frozen_qc["bond"]["missing_param_count"] == 0
                    and frozen_qc["bond"]["fail_count"] == 0
                    and frozen_qc["detect"]["piercing_count"] == 0
                )
                frozen_attempt = {
                    "stage": f"frozenclashmin{round_id}",
                    "candidate": f"{prefix}_frozenclashmin{round_id}",
                    "gro": frozen_gro,
                    "lbfgs": frozen_min,
                    "bond": frozen_qc["bond"],
                    "detect": frozen_qc["detect"],
                    "accepted": frozen_accepted,
                }
                attempts.append(frozen_attempt)
                if best is None or geometry_score(frozen_attempt) < geometry_score(best):
                    best = frozen_attempt
                if frozen_accepted:
                    return {"attempts": attempts, "best": frozen_attempt, "accepted": True}
        current = min_gro

    return {"attempts": attempts, "best": best, "accepted": False}


def closed_loop_rescue(workdir: Path, start_gro: str, jobs: int, ntomp: int) -> dict:
    attempts: list[dict] = []

    current = bond_repair(
        workdir,
        start_gro,
        "auto_geom_closed_loop_bond1",
        max_step_a=0.08,
        max_bonds=80,
        target_delta_a=0.04,
        threshold_a=0.22,
        max_cycles=80,
        same_residue_depth=3,
        cross_residue_depth=1,
        atom_depth_cross=1,
        decay=0.5,
    )
    attempts.append({"stage": "bond1", **final_qc(workdir, current, "auto_geom_closed_loop_bond1", jobs)})

    current = untangle_only_mode(
        workdir,
        current,
        "auto_geom_closed_loop_ringbig",
        jobs,
        mode="ring-residue",
        max_cycles=4,
        margin_a=0.5,
        max_step_a=1.2,
        neighbor_depth=1,
    )
    attempts.append({"stage": "ringbig", **final_qc(workdir, current, "auto_geom_closed_loop_ringbig", jobs)})

    current = bond_repair(
        workdir,
        current,
        "auto_geom_closed_loop_bond2",
        max_step_a=0.08,
        max_bonds=80,
        target_delta_a=0.04,
        threshold_a=0.22,
        max_cycles=80,
        same_residue_depth=3,
        cross_residue_depth=1,
        atom_depth_cross=1,
        decay=0.5,
    )
    attempts.append({"stage": "bond2", **final_qc(workdir, current, "auto_geom_closed_loop_bond2", jobs)})

    for round_id in range(1, 4):
        qc = final_qc(workdir, current, f"auto_geom_closed_loop_premini{round_id}", jobs)
        attempts.append({"stage": f"premini{round_id}", **qc})
        if qc["accepted_geometry"]:
            break
        if qc["detect"]["piercing_count"] > 0:
            current = untangle_only_mode(
                workdir,
                current,
                f"auto_geom_closed_loop_smallunt{round_id}",
                jobs,
                mode="ring-residue",
                max_cycles=2,
                margin_a=0.2,
                max_step_a=0.25,
                neighbor_depth=1,
            )
            attempts.append({"stage": f"smallunt{round_id}", **final_qc(workdir, current, f"auto_geom_closed_loop_smallunt{round_id}", jobs)})
        current = bond_repair(
            workdir,
            current,
            f"auto_geom_closed_loop_bondtail{round_id}",
            max_step_a=0.03,
            max_bonds=20,
            target_delta_a=0.08,
            threshold_a=0.22,
            max_cycles=40,
            same_residue_depth=3,
            cross_residue_depth=1,
            atom_depth_cross=1,
            decay=0.5,
        )
        attempts.append({"stage": f"bondtail{round_id}", **final_qc(workdir, current, f"auto_geom_closed_loop_bondtail{round_id}", jobs)})

    premin_qc = final_qc(workdir, current, "auto_geom_closed_loop_pre_remin", jobs)
    attempts.append({"stage": "pre_remin", **premin_qc})
    if not premin_qc["accepted_geometry"]:
        return {"attempts": attempts, "accepted": False, "best": None}

    final_gro, final_min = run_lbfgs(
        workdir,
        current,
        "auto_geom_closed_loop_remin",
        ntomp,
        allow_fail=True,
        mdp="opt_xyz_microstep.mdp",
    )
    if not (workdir / final_gro).exists():
        return {
            "attempts": attempts,
            "accepted": False,
            "best": {"gro": final_gro, "lbfgs": final_min, "accepted": False},
        }
    qc = final_qc(workdir, final_gro, "auto_geom_closed_loop_remin", jobs)
    accepted = (
        final_min["lbfgs_ok"]
        and qc["bond"]["missing_param_count"] == 0
        and qc["bond"]["fail_count"] == 0
        and qc["detect"]["piercing_count"] == 0
    )
    best = {
        "candidate": "closed_loop",
        "gro": final_gro,
        "lbfgs": final_min,
        "bond": qc["bond"],
        "detect": qc["detect"],
        "accepted": accepted,
    }
    attempts.append({"stage": "remin", **qc, "lbfgs": final_min, "accepted": accepted})
    if not accepted:
        post = post_min_cleanup_rescue(
            workdir,
            final_gro,
            "auto_geom_closed_loop_postmin",
            jobs,
            ntomp,
            max_rounds=4,
        )
        attempts.append({"stage": "postmin", **post})
        if post["accepted"]:
            return {"attempts": attempts, "accepted": True, "best": post["best"]}
        if post.get("best") is not None and geometry_score(post["best"]) < geometry_score(best):
            best = post["best"]
    return {"attempts": attempts, "accepted": accepted, "best": best}


def update_best_attempt(best: dict | None, attempt: dict) -> dict:
    if best is None or geometry_score(attempt) < geometry_score(best):
        return attempt
    return best


def default_lammps_command() -> str:
    configured = os.environ.get("XPOLY_LAMMPS_CMD")
    if configured:
        return configured
    bundled = Path("/tmp/xpoly_lammps_venv/bin/lmp")
    if bundled.exists():
        return str(bundled)
    return "lmp"


def lammps_subprocess_env(lammps_command: str) -> dict[str, str]:
    env = os.environ.copy()
    additions: list[str] = []
    if lammps_command.startswith("/tmp/xpoly_lammps_venv/bin/lmp"):
        additions.extend(
            [
            "/tmp/xpoly_lammps_venv/lib",
            "/tmp/xpoly_lammps_venv/lib/mpich",
            "/tmp/xpoly_lammps_venv/lib/mpich/libfabric",
            "/tmp/xpoly_lammps_venv/lib/mpich/ucx",
            "/tmp/xpoly_lammps_venv/lib/python3.13/site-packages/lammps.libs",
            "/tmp/xpoly_lammps_venv/lib/python3.13/site-packages/lammps",
            ]
        )
    if lammps_command.startswith("/home/terry/Desktop/Software/miniconda3/bin/lmp"):
        conda_root = Path("/home/terry/Desktop/Software/miniconda3")
        additions.extend(
            [
                str(conda_root / "pkgs" / "mpich-5.0.1-h6f9170e_0" / "lib"),
                str(conda_root / "pkgs" / "ucx-1.20.1-hbe80e26_0" / "lib"),
                str(conda_root / "pkgs" / "rdma-core-63.0-h192683f_1" / "lib"),
                str(conda_root / "pkgs" / "libfabric1-2.6.0-h6b3ec72_0" / "lib"),
                str(conda_root / "lib"),
            ]
        )
        # Avoid accidentally picking up UCX transports from an HPC module when
        # running the conda LAMMPS binary inside restricted execution contexts.
        env.setdefault("UCX_TLS", "self,tcp")
        env.setdefault("FI_PROVIDER", "tcp")
    if additions:
        current = env.get("LD_LIBRARY_PATH", "")
        pieces = additions + ([current] if current else [])
        env["LD_LIBRARY_PATH"] = ":".join(pieces)
    return env


def normalize_segmented_min_summary(summary: dict | None) -> dict:
    if not summary:
        return {"lbfgs_ok": False, "maximum_force": None, "method": "segmented_lammps_smoke"}
    normalized = dict(summary)
    if "lbfgs_ok" not in normalized and "ok" in normalized:
        normalized["lbfgs_ok"] = bool(normalized["ok"])
    normalized["method"] = "segmented_lammps_smoke"
    return normalized


def segmented_lammps_smoke_rescue(
    workdir: Path,
    source_items: list[dict],
    jobs: int,
    ntomp: int,
    prefix: str = "auto_geom_lammps_smoke",
    max_sources: int = 3,
) -> dict:
    attempts: list[dict] = []
    best: dict | None = None
    lammps_command = default_lammps_command()

    for rescue_index, source_item in enumerate(source_items[:max_sources]):
        source_gro = str(source_item["candidate_source"])
        run_prefix = f"{prefix}_{rescue_index:03d}"
        command = [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "run_segmented_postmin_loop.py"),
            "--workdir",
            str(workdir),
            "--start-gro",
            source_gro,
            "--prefix",
            run_prefix,
            "--rounds",
            "3",
            "--jobs",
            str(jobs),
            "--ntomp",
            str(ntomp),
            "--lammps-soft-pre",
            "--lammps-command",
            lammps_command,
            "--lammps-profile",
            "smoke",
            "--lammps-run-steps",
            "5000",
            "--soft-a",
            "20",
            "--soft-cutoff-a",
            "2.5",
            "--special-14-scale",
            "0.5",
            "--pair-heavy-action",
            "atomwise",
            "--pair-max-heavy-step-a",
            "0.05",
        ]
        log_path = workdir / f"{run_prefix}.stdout"
        with log_path.open("w", encoding="utf-8") as handle:
            proc = subprocess.run(
                cpu_bound_command(command),
                cwd=ROOT,
                env=lammps_subprocess_env(lammps_command),
                text=True,
                stdout=handle,
                stderr=subprocess.STDOUT,
            )

        summary_path = workdir / f"{run_prefix}_summary.json"
        if not summary_path.exists():
            attempt = {
                "stage": f"lammps_smoke{rescue_index:03d}",
                "candidate_source": source_gro,
                "returncode": proc.returncode,
                "stdout": log_path.name,
                "accepted": False,
            }
            attempts.append(attempt)
            continue

        segmented_summary = json.loads(summary_path.read_text(encoding="utf-8"))
        final_gro = segmented_summary.get("final_gro")
        accepted_step = None
        for step in segmented_summary.get("attempts", []):
            if step.get("accepted"):
                accepted_step = step
                break
        min_summary = normalize_segmented_min_summary(
            (accepted_step or {}).get("pre_lbfgs")
            or (accepted_step or {}).get("lbfgs")
            or (accepted_step or {}).get("gmx")
        )
        if final_gro and (workdir / str(final_gro)).exists():
            qc = final_qc(workdir, str(final_gro), f"{run_prefix}_final", jobs)
            accepted = (
                bool(segmented_summary.get("accepted"))
                and bool(min_summary.get("lbfgs_ok"))
                and qc["bond"]["missing_param_count"] == 0
                and qc["bond"]["fail_count"] == 0
                and qc["detect"]["piercing_count"] == 0
            )
            attempt = {
                "stage": f"lammps_smoke{rescue_index:03d}",
                "candidate": run_prefix,
                "candidate_source": source_gro,
                "gro": str(final_gro),
                "lbfgs": min_summary,
                "bond": qc["bond"],
                "detect": qc["detect"],
                "segmented_summary": summary_path.name,
                "stdout": log_path.name,
                "accepted": accepted,
            }
        else:
            attempt = {
                "stage": f"lammps_smoke{rescue_index:03d}",
                "candidate": run_prefix,
                "candidate_source": source_gro,
                "returncode": proc.returncode,
                "segmented_summary": summary_path.name,
                "stdout": log_path.name,
                "accepted": False,
            }
        attempts.append(attempt)
        if "bond" in attempt and "detect" in attempt:
            best = update_best_attempt(best, attempt)
        if attempt["accepted"]:
            return {"attempts": attempts, "accepted": True, "best": attempt}

    return {"attempts": attempts, "accepted": False, "best": best}


def staged_bond_untangle_rescue(
    workdir: Path,
    start_gro: str,
    prefix: str,
    jobs: int,
    max_rounds: int = 14,
) -> dict:
    attempts: list[dict] = []
    best: dict | None = None
    current = start_gro

    def record(stage: str, gro: str) -> dict:
        nonlocal best
        qc = final_qc(workdir, gro, f"{prefix}_{stage}", jobs)
        attempt = {
            "stage": stage,
            "candidate": f"{prefix}_{stage}",
            "gro": gro,
            "lbfgs": {"lbfgs_ok": True, "method": "geometry_only_pre_stability"},
            "bond": qc["bond"],
            "detect": qc["detect"],
            "accepted": qc["accepted_geometry"],
        }
        attempts.append(attempt)
        best = update_best_attempt(best, attempt)
        return attempt

    for round_id in range(1, max_rounds + 1):
        start_attempt = record(f"round{round_id}_start", current)
        if start_attempt["accepted"]:
            return {"attempts": attempts, "accepted": True, "best": start_attempt}

        if start_attempt["bond"]["fail_count"] > 0:
            current = bond_repair(
                workdir,
                current,
                f"{prefix}_round{round_id}_long",
                max_step_a=0.04,
                max_bonds=120,
                target_delta_a=0.12,
                threshold_a=0.25,
                max_cycles=3,
                same_residue_depth=3,
                cross_residue_depth=1,
                atom_depth_cross=1,
                decay=0.45,
                positive_only=True,
            )
            long_attempt = record(f"round{round_id}_long", current)
            if long_attempt["accepted"]:
                return {"attempts": attempts, "accepted": True, "best": long_attempt}

            if long_attempt["detect"]["piercing_count"] > 0:
                current = untangle_only_mode(
                    workdir,
                    current,
                    f"{prefix}_round{round_id}_long_ringunt",
                    jobs,
                    mode="ring-residue",
                    max_cycles=4,
                    margin_a=0.3,
                    max_step_a=0.3,
                    neighbor_depth=1,
                )
                ring_attempt = record(f"round{round_id}_long_ringunt", current)
                if ring_attempt["accepted"]:
                    return {"attempts": attempts, "accepted": True, "best": ring_attempt}

            current = bond_repair(
                workdir,
                current,
                f"{prefix}_round{round_id}_short",
                max_step_a=0.025,
                max_bonds=80,
                target_delta_a=0.10,
                threshold_a=0.25,
                max_cycles=2,
                same_residue_depth=3,
                cross_residue_depth=1,
                atom_depth_cross=1,
                decay=0.45,
                negative_only=True,
            )
            short_attempt = record(f"round{round_id}_short", current)
            if short_attempt["accepted"]:
                return {"attempts": attempts, "accepted": True, "best": short_attempt}

            if short_attempt["detect"]["piercing_count"] > 0:
                current = untangle_only_mode(
                    workdir,
                    current,
                    f"{prefix}_round{round_id}_short_localunt",
                    jobs,
                    mode="local",
                    max_cycles=4,
                    margin_a=0.25,
                    max_step_a=0.25,
                    neighbor_depth=2,
                )
                local_attempt = record(f"round{round_id}_short_localunt", current)
                if local_attempt["accepted"]:
                    return {"attempts": attempts, "accepted": True, "best": local_attempt}

        else:
            current = untangle_only_mode(
                workdir,
                current,
                f"{prefix}_round{round_id}_pierce_only",
                jobs,
                mode="ring-residue",
                max_cycles=6,
                margin_a=0.35,
                max_step_a=0.35,
                neighbor_depth=1,
            )
            pierce_attempt = record(f"round{round_id}_pierce_only", current)
            if pierce_attempt["accepted"]:
                return {"attempts": attempts, "accepted": True, "best": pierce_attempt}

        if round_id % 3 == 0:
            current = bond_repair(
                workdir,
                current,
                f"{prefix}_round{round_id}_polish",
                max_step_a=0.02,
                max_bonds=160,
                target_delta_a=0.08,
                threshold_a=0.22,
                max_cycles=2,
                same_residue_depth=3,
                cross_residue_depth=1,
                atom_depth_cross=1,
                decay=0.45,
            )
            polish_attempt = record(f"round{round_id}_polish", current)
            if polish_attempt["accepted"]:
                return {"attempts": attempts, "accepted": True, "best": polish_attempt}

    return {"attempts": attempts, "accepted": False, "best": best}


def unfrozen_stability_rescue(
    workdir: Path,
    start_gro: str,
    jobs: int,
    ntomp: int,
    prefix: str = "auto_geom_unfrozen_stability",
    max_rounds: int = 4,
) -> dict:
    attempts: list[dict] = []
    best: dict | None = None
    current = start_gro

    for round_id in range(max_rounds + 1):
        probe_gro, probe_min = run_lbfgs(
            workdir,
            current,
            f"{prefix}_probe{round_id}",
            ntomp,
            allow_fail=True,
        )
        if not (workdir / probe_gro).exists():
            attempts.append(
                {
                    "stage": f"probe{round_id}",
                    "candidate": f"{prefix}_probe{round_id}",
                    "gro": probe_gro,
                    "lbfgs": probe_min,
                    "accepted": False,
                }
            )
            if round_id == max_rounds:
                break
        else:
            probe_qc = final_qc(workdir, probe_gro, f"{prefix}_probe{round_id}", jobs)
            accepted = (
                probe_min["lbfgs_ok"]
                and probe_qc["bond"]["missing_param_count"] == 0
                and probe_qc["bond"]["fail_count"] == 0
                and probe_qc["detect"]["piercing_count"] == 0
            )
            attempt = {
                "stage": f"probe{round_id}",
                "candidate": f"{prefix}_probe{round_id}",
                "gro": probe_gro,
                "lbfgs": probe_min,
                "bond": probe_qc["bond"],
                "detect": probe_qc["detect"],
                "accepted": accepted,
            }
            attempts.append(attempt)
            best = update_best_attempt(best, attempt)
            if accepted:
                return {"attempts": attempts, "accepted": True, "best": attempt}
            current = probe_gro
            if round_id == max_rounds:
                break

        current = bond_repair(
            workdir,
            current,
            f"{prefix}_bond{round_id + 1}",
            max_step_a=0.08,
            max_bonds=260,
            target_delta_a=0.04,
            threshold_a=0.12,
            max_cycles=500,
            same_residue_depth=3,
            cross_residue_depth=1,
            atom_depth_cross=1,
            decay=0.45,
        )
        bond_attempt = {"stage": f"bond{round_id + 1}", **final_qc(workdir, current, f"{prefix}_bond{round_id + 1}", jobs), "accepted": False}
        attempts.append(bond_attempt)
        best = update_best_attempt(best, {"candidate": f"{prefix}_bond{round_id + 1}", **bond_attempt})

        if bond_attempt["detect"]["piercing_count"] > 0:
            current = untangle_only_mode(
                workdir,
                current,
                f"{prefix}_ringunt{round_id + 1}",
                jobs,
                mode="ring-residue",
                max_cycles=10,
                margin_a=0.35,
                max_step_a=0.35,
                neighbor_depth=1,
            )
            ring_attempt = {"stage": f"ringunt{round_id + 1}", **final_qc(workdir, current, f"{prefix}_ringunt{round_id + 1}", jobs), "accepted": False}
            attempts.append(ring_attempt)
            best = update_best_attempt(best, {"candidate": f"{prefix}_ringunt{round_id + 1}", **ring_attempt})

        if attempts[-1].get("detect", {}).get("piercing_count", 0) > 0:
            current = untangle_only_mode(
                workdir,
                current,
                f"{prefix}_localunt{round_id + 1}",
                jobs,
                mode="local",
                max_cycles=10,
                margin_a=0.3,
                max_step_a=0.25,
                neighbor_depth=2,
            )
            local_attempt = {"stage": f"localunt{round_id + 1}", **final_qc(workdir, current, f"{prefix}_localunt{round_id + 1}", jobs), "accepted": False}
            attempts.append(local_attempt)
            best = update_best_attempt(best, {"candidate": f"{prefix}_localunt{round_id + 1}", **local_attempt})

        clash_out = f"{prefix}_clash{round_id + 1}.gro"
        run(
            [
                sys.executable,
                str(ROOT / "pe_cc_smoke" / "relieve_clashes.py"),
                "--workdir",
                ".",
                "--gro",
                current,
                "--top",
                "topol.top",
                "--out",
                clash_out,
                "--summary",
                f"{prefix}_clash{round_id + 1}.json",
                "--cycles-tsv",
                f"{prefix}_clash{round_id + 1}.tsv",
                "--cutoff-a",
                "0.7",
                "--max-step-a",
                "0.25",
                "--max-cycles",
                "40",
                "--max-clashes-per-cycle",
                "60",
                "--exclude-depth",
                "2",
                "--include-same-residue-h",
            ],
            workdir,
            allow_fail=True,
        )
        if (workdir / clash_out).exists():
            current = clash_out

        current = bond_repair(
            workdir,
            current,
            f"{prefix}_prebias{round_id + 1}",
            max_step_a=0.03,
            max_bonds=220,
            target_delta_a=0.02,
            threshold_a=0.06,
            max_cycles=300,
            same_residue_depth=3,
            cross_residue_depth=1,
            atom_depth_cross=1,
            decay=0.45,
            target_signed_delta_a=-0.035,
            positive_only=True,
        )
        prebias_attempt = {"stage": f"prebias{round_id + 1}", **final_qc(workdir, current, f"{prefix}_prebias{round_id + 1}", jobs), "accepted": False}
        attempts.append(prebias_attempt)
        best = update_best_attempt(best, {"candidate": f"{prefix}_prebias{round_id + 1}", **prebias_attempt})

    return {"attempts": attempts, "accepted": False, "best": best}


def iter_stable_endpoint_candidates(workdir: Path, preferred: list[str]) -> list[str]:
    seen: set[str] = set()
    candidates: list[str] = []
    patterns = [
        "auto_geom_unfrozen_stability_probe*.gro",
        "auto_geom_rescue_*_smallstep.gro",
        "auto_geom_rescue_*_lbfgs.gro",
        "auto_geom_rescue_*_micro.gro",
        "auto_geom_rescue_*.gro",
        "auto_geom_closed_loop_remin.gro",
        "auto_geom_closed_loop_postmin_micro*.gro",
        "auto_geom_closed_loop_*.gro",
        "auto_geom_endpoint_select*_pre_xyz_lbfgs.gro",
        "auto_geom_endpoint_select*_gmx.gro",
        "auto_geom_endpoint_select_smokefallback*_pre_xyz_lbfgs.gro",
        "auto_geom_unfrozen_stability_lammps_smoke*_pre_xyz_lbfgs.gro",
        "auto_geom_unfrozen_stability_lammps_smoke*_gmx.gro",
        "auto_geom_bondrepair*.gro",
        "auto_geom_postlbfgs_bondrepair.gro",
        "auto_geom_final_micro.gro",
        "auto_geom_final_lbfgs.gro",
        "auto_geom_loop2*.gro",
        "auto_geom_loop3*.gro",
        "seg*_em.gro",
        "seg*_gmx.gro",
        "seg*_lbfgs.gro",
    ]

    def add(name: str) -> None:
        if not name or name in seen:
            return
        if name.startswith("#") or name.startswith("final_unconstrained_em"):
            return
        if name.startswith("auto_geom_loop0"):
            return
        if (workdir / name).exists():
            seen.add(name)
            candidates.append(name)

    for name in preferred:
        add(name)
    for pattern in patterns:
        for path in sorted(workdir.glob(pattern)):
            add(path.name)
    return candidates


def existing_endpoint_stability_probe(
    workdir: Path,
    preferred: list[str],
    jobs: int,
    ntomp: int,
    prefix: str = "auto_geom_existing_endpoint_stability",
    max_candidates: int = 12,
) -> dict:
    attempts: list[dict] = []
    best: dict | None = None
    candidates = iter_stable_endpoint_candidates(workdir, preferred)[:max_candidates]
    for index, candidate in enumerate(candidates):
        source_qc = final_qc(workdir, candidate, f"{prefix}_{index:03d}_source", jobs)
        source_attempt = {
            "stage": f"source{index:03d}",
            "candidate_source": candidate,
            **source_qc,
            "accepted": False,
        }
        attempts.append(source_attempt)
        best = update_best_attempt(best, {"candidate": f"{prefix}_{index:03d}_source", **source_attempt})
        if (
            source_qc["bond"]["missing_param_count"] != 0
            or source_qc["bond"]["fail_count"] != 0
            or source_qc["detect"]["piercing_count"] != 0
        ):
            continue
        stability = unfrozen_stability_rescue(
            workdir,
            candidate,
            jobs,
            ntomp,
            prefix=f"{prefix}_{index:03d}",
            max_rounds=0,
        )
        attempts.append(
            {
                "stage": f"probe{index:03d}",
                "candidate_source": candidate,
                "stability": stability,
                "accepted": stability["accepted"],
            }
        )
        if stability.get("best") is not None:
            best = update_best_attempt(best, stability["best"])
        if stability["accepted"]:
            return {"attempts": attempts, "accepted": True, "best": stability["best"]}
    return {"attempts": attempts, "accepted": False, "best": best}


def endpoint_selection_rescue(
    workdir: Path,
    preferred: list[str],
    jobs: int,
    ntomp: int,
    prefix: str = "auto_geom_endpoint_select",
    max_candidates: int = 8,
) -> dict:
    attempts: list[dict] = []
    best: dict | None = None
    configured_max = os.environ.get("XPOLY_ENDPOINT_MAX_CANDIDATES")
    if configured_max:
        max_candidates = max(1, int(configured_max))
    candidates = iter_stable_endpoint_candidates(workdir, preferred)[:max_candidates]
    source_items: list[dict] = []
    all_source_items: list[dict] = []

    for index, candidate in enumerate(candidates):
        source_prefix = f"{prefix}_{index:03d}_source"
        source_qc = final_qc(workdir, candidate, source_prefix, jobs)
        clash02 = clash_probe(workdir, candidate, f"{source_prefix}_clash02_probe", cutoff_a=0.2)
        clash04 = clash_probe(workdir, candidate, f"{source_prefix}_clash04_probe", cutoff_a=0.4)
        source_attempt = {
            "stage": f"source{index:03d}",
            "candidate_source": candidate,
            **source_qc,
            "clash02": clash02,
            "clash04": clash04,
            "accepted": False,
        }
        attempts.append(source_attempt)
        source_best = {"candidate": source_prefix, **source_attempt}
        best = update_best_attempt(best, source_best)
        source_item = {
            "index": index,
            "candidate_source": candidate,
            "candidate": source_prefix,
            "gro": candidate,
            "bond": source_qc["bond"],
            "detect": source_qc["detect"],
            "clash02": clash02,
            "clash04": clash04,
            "accepted_geometry": source_qc["accepted_geometry"],
        }
        all_source_items.append(source_item)
        if not source_qc["accepted_geometry"]:
            continue
        source_items.append(source_item)

    source_items = sorted(source_items, key=endpoint_candidate_score)

    for source_item in source_items:
        index = int(source_item["index"])
        candidate = str(source_item["candidate_source"])
        preconditioned = precondition_endpoint_geometries(
            workdir,
            candidate,
            f"{prefix}_{index:03d}_precond",
            jobs,
        )
        attempts.append(
            {
                "stage": f"precondition{index:03d}",
                "candidate_source": candidate,
                "preconditioned": preconditioned,
                "accepted": False,
            }
        )
        probe_sources = [
            item
            for item in preconditioned
            if item.get("accepted_geometry")
            and item.get("bond", {}).get("missing_param_count") == 0
            and item.get("bond", {}).get("fail_count") == 0
            and item.get("detect", {}).get("piercing_count") == 0
        ]
        for variant_index, item in enumerate(probe_sources[:4]):
            probe_source = str(item["gro"])
            probe_prefix = f"{prefix}_{index:03d}_{variant_index:02d}_probe"
            probe_gro, probe_min = run_lbfgs(
                workdir,
                probe_source,
                probe_prefix,
                ntomp,
                allow_fail=True,
            )
            if not (workdir / probe_gro).exists():
                attempts.append(
                    {
                        "stage": f"probe{index:03d}_{variant_index:02d}",
                        "candidate": probe_prefix,
                        "candidate_source": candidate,
                        "probe_source": probe_source,
                        "gro": probe_gro,
                        "lbfgs": probe_min,
                        "accepted": False,
                    }
                )
                continue

            probe_qc = final_qc(workdir, probe_gro, probe_prefix, jobs)
            accepted = (
                probe_min["lbfgs_ok"]
                and probe_qc["bond"]["missing_param_count"] == 0
                and probe_qc["bond"]["fail_count"] == 0
                and probe_qc["detect"]["piercing_count"] == 0
            )
            attempt = {
                "stage": f"probe{index:03d}_{variant_index:02d}",
                "candidate": probe_prefix,
                "candidate_source": candidate,
                "probe_source": probe_source,
                "gro": probe_gro,
                "lbfgs": probe_min,
                "bond": probe_qc["bond"],
                "detect": probe_qc["detect"],
                "accepted": accepted,
            }
            attempts.append(attempt)
            best = update_best_attempt(best, attempt)
            if accepted:
                return {"attempts": attempts, "accepted": True, "best": attempt}

    smoke_candidates = source_items or sorted(all_source_items, key=endpoint_candidate_score)
    lammps_smoke = segmented_lammps_smoke_rescue(
        workdir,
        smoke_candidates,
        jobs,
        ntomp,
        prefix=f"{prefix}_lammps_smoke",
        max_sources=3,
    )
    attempts.append({"stage": "lammps_smoke", **lammps_smoke})
    if lammps_smoke["accepted"]:
        return {"attempts": attempts, "accepted": True, "best": lammps_smoke["best"]}
    if lammps_smoke.get("best") is not None:
        best = update_best_attempt(best, lammps_smoke["best"])

    return {"attempts": attempts, "accepted": False, "best": best}


def rescue_final(workdir: Path, start_gro: str, jobs: int, ntomp: int) -> dict:
    attempts: list[dict] = []

    rescue_bond = bond_repair(
        workdir,
        start_gro,
        "auto_geom_rescue_bondrepair",
        max_step_a=0.08,
        max_bonds=100,
        target_delta_a=0.05,
        threshold_a=0.15,
        max_cycles=500,
    )
    rescue_qc = final_qc(workdir, rescue_bond, "auto_geom_rescue_bondrepair", jobs)
    rescue_attempt = {"candidate": "bondrepair", **rescue_qc, "accepted": False}
    attempts.append(rescue_attempt)
    best: dict | None = rescue_attempt

    gentle = post_min_cleanup_rescue(
        workdir,
        rescue_bond,
        "auto_geom_rescue_bondrepair_gentle",
        jobs,
        ntomp,
        max_rounds=6,
    )
    attempts.append({"candidate": "bondrepair_gentle", **gentle})
    if gentle["accepted"]:
        return {"attempts": attempts, "best": gentle["best"], "accepted": True}
    if gentle.get("best") is not None and geometry_score(gentle["best"]) < geometry_score(best):
        best = gentle["best"]

    if rescue_qc["accepted_geometry"]:
        probe_gro, probe_min = run_lbfgs(
            workdir,
            rescue_bond,
            "auto_geom_rescue_bondrepair_probe",
            ntomp,
            allow_fail=True,
        )
        if (workdir / probe_gro).exists():
            probe_qc = final_qc(workdir, probe_gro, "auto_geom_rescue_bondrepair_probe", jobs)
            probe_accepted = (
                probe_min["lbfgs_ok"]
                and probe_qc["bond"]["missing_param_count"] == 0
                and probe_qc["bond"]["fail_count"] == 0
                and probe_qc["detect"]["piercing_count"] == 0
            )
            probe_attempt = {
                "candidate": "bondrepair_probe",
                "gro": probe_gro,
                "lbfgs": probe_min,
                "bond": probe_qc["bond"],
                "detect": probe_qc["detect"],
                "accepted": probe_accepted,
            }
            attempts.append(probe_attempt)
            if geometry_score(probe_attempt) < geometry_score(best):
                best = probe_attempt
            if probe_accepted:
                return {"attempts": attempts, "best": probe_attempt, "accepted": True}

            frozen_gro, frozen_min = run_frozen_local_min(
                workdir,
                rescue_bond,
                "auto_geom_rescue_bondrepair_frozen",
                ntomp,
                source_qc_csv="auto_geom_rescue_bondrepair_probe_bond_param_qc.csv",
            )
            if (workdir / frozen_gro).exists():
                frozen_qc = final_qc(workdir, frozen_gro, "auto_geom_rescue_bondrepair_frozen", jobs)
                frozen_accepted = (
                    frozen_min["lbfgs_ok"]
                    and frozen_qc["bond"]["missing_param_count"] == 0
                    and frozen_qc["bond"]["fail_count"] == 0
                    and frozen_qc["detect"]["piercing_count"] == 0
                )
                frozen_attempt = {
                    "candidate": "bondrepair_frozen",
                    "gro": frozen_gro,
                    "lbfgs": frozen_min,
                    "bond": frozen_qc["bond"],
                    "detect": frozen_qc["detect"],
                    "accepted": frozen_accepted,
                }
                attempts.append(frozen_attempt)
                if geometry_score(frozen_attempt) < geometry_score(best):
                    best = frozen_attempt
                if frozen_accepted:
                    return {"attempts": attempts, "best": frozen_attempt, "accepted": True}

    candidates: list[tuple[str, dict[str, object]]] = [
        (
            "ringres",
            {
                "mode": "ring-residue",
                "max_cycles": 12,
                "margin_a": 0.35,
                "max_step_a": 0.12,
                "neighbor_depth": 1,
            },
        ),
        (
            "residue",
            {
                "mode": "residue",
                "max_cycles": 12,
                "margin_a": 0.35,
                "max_step_a": 0.15,
                "neighbor_depth": 2,
            },
        ),
        (
            "local",
            {
                "mode": "local",
                "max_cycles": 12,
                "margin_a": 0.35,
                "max_step_a": 0.15,
                "neighbor_depth": 2,
            },
        ),
    ]

    for name, params in candidates:
        untangled = targeted_untangle_mode(
            workdir,
            rescue_bond,
            f"auto_geom_rescue_{name}",
            jobs,
            mode=str(params["mode"]),
            max_cycles=int(params["max_cycles"]),
            margin_a=float(params["margin_a"]),
            max_step_a=float(params["max_step_a"]),
            neighbor_depth=int(params["neighbor_depth"]),
        )
        untangled_qc = final_qc(workdir, untangled, f"auto_geom_rescue_{name}_premin", jobs)
        attempts.append({"candidate": f"{name}_premin", **untangled_qc, "accepted": False})
        if geometry_score({"bond": untangled_qc["bond"], "detect": untangled_qc["detect"]}) < geometry_score(best):
            best = {"candidate": f"{name}_premin", **untangled_qc, "accepted": False}

        min_gro, lbfgs = run_lbfgs(
            workdir,
            untangled,
            f"auto_geom_rescue_{name}_micro",
            ntomp,
            allow_fail=True,
            mdp="opt_xyz_microstep.mdp",
        )
        if not (workdir / min_gro).exists():
            attempts.append({"gro": min_gro, "lbfgs": lbfgs, "accepted": False, "candidate": name})
            continue
        qc = final_qc(workdir, min_gro, f"auto_geom_rescue_{name}_micro", jobs)
        attempt = {
            "candidate": name,
            "gro": min_gro,
            "lbfgs": lbfgs,
            "bond": qc["bond"],
            "detect": qc["detect"],
            "accepted": (
                lbfgs["lbfgs_ok"]
                and qc["bond"]["missing_param_count"] == 0
                and qc["bond"]["fail_count"] == 0
                and qc["detect"]["piercing_count"] == 0
            ),
        }
        attempts.append(attempt)
        if attempt["accepted"]:
            best = attempt
            break
        if geometry_score(attempt) < geometry_score(best):
            best = attempt

        post = post_min_cleanup_rescue(
            workdir,
            min_gro,
            f"auto_geom_rescue_{name}_gentle",
            jobs,
            ntomp,
            max_rounds=4,
        )
        attempts.append({"candidate": f"{name}_gentle", **post})
        if post["accepted"]:
            best = post["best"]
            break
        if post.get("best") is not None and geometry_score(post["best"]) < geometry_score(best):
            best = post["best"]
        if (
            qc["bond"]["missing_param_count"] == 0
            and qc["bond"]["fail_count"] <= 12
            and qc["detect"]["piercing_count"] <= 5
        ):
            post = post_min_cleanup_rescue(
                workdir,
                min_gro,
                f"auto_geom_rescue_{name}_postmin",
                jobs,
                ntomp,
                max_rounds=4,
            )
            attempts.append({"candidate": f"{name}_postmin", **post})
            if post["accepted"]:
                best = post["best"]
                break
            if post.get("best") is not None:
                post_best = post["best"]
                if best is None or geometry_score(post_best) < geometry_score(best):
                    best = post_best
        if (
            lbfgs["lbfgs_ok"]
            and qc["detect"]["piercing_count"] == 0
            and qc["bond"]["missing_param_count"] == 0
            and 0 < qc["bond"]["fail_count"] <= 10
        ):
            current = min_gro
            for round_id in range(1, 4):
                post = bond_repair(
                    workdir,
                    current,
                    f"auto_geom_rescue_{name}_postbond{round_id}",
                    max_step_a=0.04 if round_id == 1 else 0.03,
                    max_bonds=30,
                    target_delta_a=0.03 if round_id > 1 else 0.05,
                    threshold_a=0.15,
                    max_cycles=300,
                    same_residue_depth=3,
                    cross_residue_depth=1,
                    atom_depth_cross=1,
                    decay=0.5,
                )
                post_det = detect(workdir, post, f"auto_geom_rescue_{name}_postbond{round_id}", jobs)
                if post_det["piercing_count"] != 0:
                    attempts.append(
                        {
                            "candidate": f"{name}_postbond{round_id}",
                            "gro": post,
                            "lbfgs": {"lbfgs_ok": False, "maximum_force": None, "mdp": "none"},
                            "bond": bond_qc(workdir, post, f"auto_geom_rescue_{name}_postbond{round_id}_premin"),
                            "detect": post_det,
                            "accepted": False,
                        }
                    )
                    break
                post_min_gro, post_min = run_lbfgs(
                    workdir,
                    post,
                    f"auto_geom_rescue_{name}_postbond{round_id}_smallstep",
                    ntomp,
                    allow_fail=True,
                    mdp="opt_2D_smallstep.mdp",
                )
                if not (workdir / post_min_gro).exists():
                    attempts.append(
                        {
                            "candidate": f"{name}_postbond{round_id}",
                            "gro": post_min_gro,
                            "lbfgs": post_min,
                            "accepted": False,
                        }
                    )
                    break
                post_qc = final_qc(workdir, post_min_gro, f"auto_geom_rescue_{name}_postbond{round_id}_smallstep", jobs)
                post_attempt = {
                    "candidate": f"{name}_postbond{round_id}",
                    "gro": post_min_gro,
                    "lbfgs": post_min,
                    "bond": post_qc["bond"],
                    "detect": post_qc["detect"],
                    "accepted": (
                        post_min["lbfgs_ok"]
                        and post_qc["bond"]["missing_param_count"] == 0
                        and post_qc["bond"]["fail_count"] == 0
                        and post_qc["detect"]["piercing_count"] == 0
                    ),
                }
                attempts.append(post_attempt)
                if post_attempt["accepted"]:
                    best = post_attempt
                    break
                current = post_min_gro
            if best is not None and best.get("accepted"):
                break
        if best is None:
            best = attempt
        else:
            old_score = (
                int(best["bond"]["fail_count"]) * 1000
                + int(best["detect"]["piercing_count"]) * 100
                + float(best["bond"]["max_abs_delta_a"])
            )
            new_score = (
                int(attempt["bond"]["fail_count"]) * 1000
                + int(attempt["detect"]["piercing_count"]) * 100
                + float(attempt["bond"]["max_abs_delta_a"])
            )
            if new_score < old_score:
                best = attempt

    return {"attempts": attempts, "best": best, "accepted": bool(best and best.get("accepted"))}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", required=True)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--ntomp", type=int, default=8)
    args = parser.parse_args()

    workdir = Path(args.workdir).resolve()
    lbfgs_mdp = workdir / "opt_2D_lbfgs.mdp"
    if not lbfgs_mdp.exists():
        source = ROOT / "xlink120_parallel_cleanup_20260703" / "sample_00" / "opt_2D_lbfgs.mdp"
        lbfgs_mdp.write_text(source.read_text(encoding="utf-8"), encoding="utf-8")

    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "restore_residue_template.py"),
            "--workdir",
            ".",
            "--gro",
            "conf.gro",
            "--template",
            "2C.pdb",
            "--resname",
            "2C5",
            "--anchor-atoms",
            "C02,C01,C03,C04",
            "--max-anchor-rmsd-a",
            "50.0",
            "--out",
            "auto_geom_template.gro",
            "--summary",
            "auto_geom_template.json",
        ],
        workdir,
    )
    loop0 = cleanup_loop(workdir, "auto_geom_template.gro", "auto_geom_loop0", args.jobs, 4, 4, 1.0, 1.5, 0.8)
    bond1 = bond_repair(workdir, loop0, "auto_geom_bondrepair1", 0.25, 400, 0.10)
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "relieve_clashes.py"),
            "--workdir",
            ".",
            "--gro",
            bond1,
            "--top",
            "topol.top",
            "--out",
            "auto_geom_bondrepair1_clash.gro",
            "--summary",
            "auto_geom_bondrepair1_clash.json",
            "--cycles-tsv",
            "auto_geom_bondrepair1_clash.tsv",
            "--cutoff-a",
            "0.7",
            "--max-step-a",
            "0.4",
            "--max-cycles",
            "80",
            "--max-clashes-per-cycle",
            "80",
            "--exclude-depth",
            "2",
            "--include-same-residue-h",
        ],
        workdir,
    )
    bond2 = bond_repair(workdir, "auto_geom_bondrepair1_clash.gro", "auto_geom_bondrepair1_clash_bondrepair", 0.15, 200, 0.10)
    lbfgs1, lbfgs1_summary = run_lbfgs(workdir, bond2, "auto_geom_bondrepair1_clash_bondrepair_lbfgs", args.ntomp)
    bond3 = bond_repair(workdir, lbfgs1, "auto_geom_postlbfgs_bondrepair", 0.15, 200, 0.10)
    loop2 = cleanup_loop(workdir, bond3, "auto_geom_loop2", args.jobs, 5, 5, 0.8, 0.8, 0.4)
    target = targeted_untangle(workdir, loop2, "auto_geom_loop3", args.jobs)
    final_gro, final_lbfgs = run_lbfgs(
        workdir,
        target,
        "auto_geom_final_micro",
        args.ntomp,
        mdp="opt_xyz_microstep.mdp",
    )
    if not final_lbfgs["lbfgs_ok"]:
        final_gro = target
        final_lbfgs = {
            **final_lbfgs,
            "gro_discarded": "auto_geom_final_micro.gro",
            "fallback_gro": target,
            "message": "discarded failed minimization coordinates; continuing from pre-minimization geometry",
        }
    final_bond = bond_qc(workdir, final_gro, "auto_geom_final")
    final_detect = detect(workdir, final_gro, "auto_geom_final", args.jobs)
    rescue = None
    accepted = (
        final_lbfgs["lbfgs_ok"]
        and final_bond["missing_param_count"] == 0
        and final_bond["fail_count"] == 0
        and final_detect["piercing_count"] == 0
    )
    if not accepted:
        endpoint_rescue = endpoint_selection_rescue(
            workdir,
            preferred=[final_gro],
            jobs=args.jobs,
            ntomp=args.ntomp,
        )
        rescue = {
            "endpoint_selection_pre_closed_loop": endpoint_rescue,
            "accepted": endpoint_rescue["accepted"],
            "best": endpoint_rescue["best"],
        }
        if rescue["accepted"]:
            best = rescue["best"]
            final_gro = best["gro"]
            final_lbfgs = best["lbfgs"]
            final_bond = best["bond"]
            final_detect = best["detect"]
            accepted = True
    if not accepted and not rescue["accepted"]:
        closed = closed_loop_rescue(workdir, final_gro, args.jobs, args.ntomp)
        rescue = {**rescue, "closed_loop": closed, "accepted": closed["accepted"], "best": closed["best"]}
        if not rescue["accepted"]:
            endpoint_rescue = endpoint_selection_rescue(
                workdir,
                preferred=[final_gro],
                jobs=args.jobs,
                ntomp=args.ntomp,
            )
            rescue = {
                "closed_loop": rescue,
                "endpoint_selection": endpoint_rescue,
                "accepted": endpoint_rescue["accepted"],
                "best": endpoint_rescue["best"],
            }
        if not rescue["accepted"]:
            legacy_rescue = rescue_final(workdir, final_gro, args.jobs, args.ntomp)
            rescue = {
                **rescue,
                "legacy": legacy_rescue,
                "accepted": legacy_rescue["accepted"],
                "best": legacy_rescue["best"],
            }
        if rescue["accepted"]:
            best = rescue["best"]
            final_gro = best["gro"]
            final_lbfgs = best["lbfgs"]
            final_bond = best["bond"]
            final_detect = best["detect"]
            accepted = True
    stability = None
    if accepted:
        stability = unfrozen_stability_rescue(workdir, final_gro, args.jobs, args.ntomp)
        if stability["accepted"]:
            best = stability["best"]
            final_gro = best["gro"]
            final_lbfgs = best["lbfgs"]
            final_bond = best["bond"]
            final_detect = best["detect"]
            accepted = True
        else:
            if stability.get("best") is not None:
                best = stability["best"]
                if "gro" in best:
                    final_gro = best["gro"]
                if "lbfgs" in best:
                    final_lbfgs = best["lbfgs"]
                if "bond" in best:
                    final_bond = best["bond"]
                if "detect" in best:
                    final_detect = best["detect"]
            accepted = False
            existing_stability = existing_endpoint_stability_probe(
                workdir,
                preferred=[final_gro],
                jobs=args.jobs,
                ntomp=args.ntomp,
            )
            stability = {
                **stability,
                "existing_endpoint_stability": existing_stability,
            }
            if existing_stability["accepted"]:
                best = existing_stability["best"]
                final_gro = best["gro"]
                final_lbfgs = best["lbfgs"]
                final_bond = best["bond"]
                final_detect = best["detect"]
                accepted = True
            if not accepted:
                smoke_items = []
                seen_smoke_sources = set()
                for source_gro in [final_gro]:
                    if not source_gro or source_gro in seen_smoke_sources:
                        continue
                    seen_smoke_sources.add(str(source_gro))
                    item = smoke_source_item(
                        workdir,
                        str(source_gro),
                        f"auto_geom_unfrozen_stability_smoke_source_{len(smoke_items):02d}",
                        args.jobs,
                    )
                    if item is not None:
                        smoke_items.append(item)
                stability_smoke = segmented_lammps_smoke_rescue(
                    workdir,
                    sorted(smoke_items, key=endpoint_candidate_score),
                    args.jobs,
                    args.ntomp,
                    prefix="auto_geom_unfrozen_stability_lammps_smoke",
                    max_sources=2,
                )
                stability = {
                    **stability,
                    "lammps_smoke": stability_smoke,
                }
                if stability_smoke["accepted"]:
                    best = stability_smoke["best"]
                    final_gro = best["gro"]
                    final_lbfgs = best["lbfgs"]
                    final_bond = best["bond"]
                    final_detect = best["detect"]
                    accepted = True
            if accepted:
                pass
            else:
                endpoint_rescue = endpoint_selection_rescue(
                    workdir,
                    preferred=[final_gro],
                    jobs=args.jobs,
                    ntomp=args.ntomp,
                )
                stability = {
                    **stability,
                    "endpoint_selection": endpoint_rescue,
                }
                if endpoint_rescue["accepted"]:
                    best = endpoint_rescue["best"]
                    final_gro = best["gro"]
                    final_lbfgs = best["lbfgs"]
                    final_bond = best["bond"]
                    final_detect = best["detect"]
                    accepted = True
            if False:
                # Kept structurally unreachable so older continuation blocks are
                # not re-entered after the explicit accepted checks above.
                pass
    summary = {
        "workdir": str(workdir),
        "final_gro": final_gro,
        "intermediate_lbfgs": lbfgs1_summary,
        "final_lbfgs": final_lbfgs,
        "final_bond_fail_count": final_bond["fail_count"],
        "final_bond_warn_count": final_bond["warn_count"],
        "final_max_abs_delta_a": final_bond["max_abs_delta_a"],
        "final_missing_params": final_bond["missing_param_count"],
        "final_piercing_count": final_detect["piercing_count"],
        "rescue": rescue,
        "unfrozen_stability": stability,
        "accepted": accepted,
    }
    (workdir / "auto_geom_pipeline_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)
    raise SystemExit(0 if summary["accepted"] else 2)


if __name__ == "__main__":
    main()
