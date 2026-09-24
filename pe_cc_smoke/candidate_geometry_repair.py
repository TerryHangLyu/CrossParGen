#!/usr/bin/env python3
"""Beam-search post-crosslink geometry repair.

The older repair scripts apply a fixed sequence.  Hard structures can bounce
between three failure modes: ring piercing, bad force-field bond lengths, and
severe nonbonded close contacts.  This driver treats each repair operation as a
candidate generator, scores every intermediate structure with the same QC
tools, and keeps several competing paths instead of committing to the latest
linear output.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


@dataclass(frozen=True)
class Metrics:
    gro: str
    source: str
    operation: str
    missing_params: int
    bond_fail_count: int
    bond_warn_count: int
    max_abs_delta_a: float
    piercing_count: int
    clash10_count: int
    clash10_min_a: float

    @property
    def accepted_premin(self) -> bool:
        return (
            self.missing_params == 0
            and self.bond_fail_count == 0
            and self.piercing_count == 0
            and self.clash10_count == 0
        )

    @property
    def rank_key(self) -> tuple[float, ...]:
        # Keep this as a tuple rather than a single opaque score.  Piercing is
        # ranked first because any bond-through-ring event is a hard geometric
        # invalidity; beam search still preserves alternate paths.
        min_clash_penalty = 0.0 if self.clash10_count == 0 else max(0.0, 1.0 - self.clash10_min_a)
        return (
            float(self.missing_params > 0),
            float(self.piercing_count),
            float(self.bond_fail_count),
            float(self.clash10_count),
            min_clash_penalty,
            self.max_abs_delta_a,
            float(self.bond_warn_count),
        )


def run(cmd: list[str], cwd: Path, log: str | None = None, allow_fail: bool = False) -> subprocess.CompletedProcess[str]:
    print("RUN", " ".join(cmd), flush=True)
    if log:
        with (cwd / log).open("w", encoding="utf-8") as handle:
            proc = subprocess.run(cmd, cwd=cwd, text=True, stdout=handle, stderr=subprocess.STDOUT)
    else:
        proc = subprocess.run(cmd, cwd=cwd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        print(proc.stdout, end="", flush=True)
    if proc.returncode and not allow_fail:
        raise SystemExit(f"command failed with returncode={proc.returncode}: {' '.join(cmd)}")
    return proc


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        return
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def evaluate(workdir: Path, gro: str, prefix: str, jobs: int, source: str, operation: str) -> Metrics:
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
            f"{prefix}_bond_qc.csv",
            "--summary",
            f"{prefix}_bond_qc.json",
        ],
        workdir,
        allow_fail=True,
    )
    bond = read_json(workdir / f"{prefix}_bond_qc.json")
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
    detect = read_json(workdir / f"{prefix}_detect_all.json")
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
            f"{prefix}_clash_probe.gro",
            "--summary",
            f"{prefix}_clash10.json",
            "--cycles-tsv",
            f"{prefix}_clash10.tsv",
            "--report",
            f"{prefix}_clash10_report.tsv",
            "--cutoff-a",
            "1.0",
            "--max-cycles",
            "0",
            "--exclude-depth",
            "3",
            "--pbc",
            "xyz",
        ],
        workdir,
    )
    clash = read_json(workdir / f"{prefix}_clash10.json")
    return Metrics(
        gro=gro,
        source=source,
        operation=operation,
        missing_params=int(bond["missing_param_count"]),
        bond_fail_count=int(bond["fail_count"]),
        bond_warn_count=int(bond["warn_count"]),
        max_abs_delta_a=float(bond["max_abs_delta_a"]),
        piercing_count=int(detect["piercing_count"]),
        clash10_count=int(clash["final_clash_count"]),
        clash10_min_a=float(clash["final_min_distance_A"]),
    )


def metric_row(iteration: int, metrics: Metrics, accepted: bool) -> dict[str, object]:
    return {
        "iteration": iteration,
        "gro": metrics.gro,
        "source": metrics.source,
        "operation": metrics.operation,
        "accepted_premin": accepted,
        "missing_params": metrics.missing_params,
        "bond_fail_count": metrics.bond_fail_count,
        "bond_warn_count": metrics.bond_warn_count,
        "max_abs_delta_a": f"{metrics.max_abs_delta_a:.6f}",
        "piercing_count": metrics.piercing_count,
        "clash10_count": metrics.clash10_count,
        "clash10_min_a": f"{metrics.clash10_min_a:.6f}",
        "rank_key": json.dumps(metrics.rank_key),
    }


def op_toposoft(workdir: Path, gro: str, prefix: str, cutoff_a: float, cycles: int, step_a: float, clash_weight: float, bond_weight: float) -> str:
    out = f"{prefix}.gro"
    run(
        [
            sys.executable,
            str(ROOT / "pe_cc_smoke" / "topology_soft_relax.py"),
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
            "--cycles-csv",
            f"{prefix}_cycles.csv",
            "--pbc",
            "xyz",
            "--exclude-depth",
            "3",
            "--clash-cutoff-a",
            str(cutoff_a),
            "--max-pairs-per-cycle",
            "6000",
            "--cycles",
            str(cycles),
            "--max-step-a",
            str(step_a),
            "--clash-weight",
            str(clash_weight),
            "--bond-weight",
            str(bond_weight),
            "--bond-deadzone-a",
            "0.02",
        ],
        workdir,
        allow_fail=True,
    )
    return out


def op_untangle(workdir: Path, gro: str, prefix: str, mode: str, cycles: int, margin_a: float, step_a: float, neighbor_depth: int, jobs: int) -> str:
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
            str(cycles),
            "--margin-a",
            str(margin_a),
            "--max-step-a",
            str(step_a),
            "--neighbor-depth",
            str(neighbor_depth),
            "--move-mode",
            mode,
            "--rigid-resnames",
            "2C5,2CD,2CU,CL",
            "--out",
            out,
            "--summary",
            f"{prefix}.json",
            "--cycles-tsv",
            f"{prefix}_cycles.tsv",
            "--report-prefix",
            f"{prefix}_detect",
            "--out-prefix",
            prefix,
        ],
        workdir,
        allow_fail=True,
    )
    return out


def op_bondrepair(workdir: Path, gro: str, prefix: str, threshold_a: float, target_a: float, step_a: float, max_bonds: int) -> str:
    out = f"{prefix}.gro"
    run(
        [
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
            f"{prefix}.json",
            "--cycles-csv",
            f"{prefix}_cycles.csv",
            "--threshold-a",
            str(threshold_a),
            "--target-delta-a",
            str(target_a),
            "--max-step-a",
            str(step_a),
            "--max-cycles",
            "350",
            "--max-bonds-per-cycle",
            str(max_bonds),
            "--same-residue-depth",
            "3",
            "--cross-residue-depth",
            "1",
            "--atom-depth-cross",
            "1",
            "--decay",
            "0.5",
        ],
        workdir,
        allow_fail=True,
    )
    return out


def op_clashrelief(workdir: Path, gro: str, prefix: str, cutoff_a: float, step_a: float, cycles: int) -> str:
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
            f"{prefix}_cycles.tsv",
            "--report",
            f"{prefix}_report.tsv",
            "--cutoff-a",
            str(cutoff_a),
            "--max-step-a",
            str(step_a),
            "--max-cycles",
            str(cycles),
            "--max-clashes-per-cycle",
            "120",
            "--exclude-depth",
            "3",
            "--pbc",
            "xyz",
        ],
        workdir,
        allow_fail=True,
    )
    return out


def generate_candidates(
    workdir: Path,
    base: Metrics,
    iteration: int,
    base_index: int,
    prefix: str,
    jobs: int,
) -> list[tuple[str, str]]:
    specs: list[tuple[str, str]] = []
    base_gro = base.gro
    stem = f"{prefix}_i{iteration:02d}_b{base_index:02d}"

    if base.clash10_count or base.bond_fail_count:
        for cutoff, cycles, step, cw, bw in [
            (1.0, 160, 0.018, 0.32, 0.55),
            (1.1, 180, 0.020, 0.34, 0.56),
            (1.2, 220, 0.022, 0.35, 0.58),
        ]:
            name = f"{stem}_{len(specs):02d}_toposoft_c{int(cutoff * 10):02d}"
            specs.append((op_toposoft(workdir, base_gro, name, cutoff, cycles, step, cw, bw), name))

    if base.piercing_count:
        for mode, cycles, margin, step, depth in [
            ("residue", 8, 0.30, 0.12, 2),
            ("ring-residue", 8, 0.28, 0.10, 1),
            ("bond-residue", 8, 0.24, 0.08, 0),
            ("local", 10, 0.35, 0.12, 2),
        ]:
            name = f"{stem}_{len(specs):02d}_untangle_{mode.replace('-', '')}"
            specs.append((op_untangle(workdir, base_gro, name, mode, cycles, margin, step, depth, jobs), name))

    if base.bond_fail_count or base.max_abs_delta_a > 0.15:
        for threshold, target, step, max_bonds in [
            (0.15, 0.05, 0.025, 40),
            (0.12, 0.04, 0.020, 80),
        ]:
            name = f"{stem}_{len(specs):02d}_bondrepair"
            specs.append((op_bondrepair(workdir, base_gro, name, threshold, target, step, max_bonds), name))

    if base.clash10_count:
        for cutoff, step, cycles in [(1.0, 0.05, 30), (0.8, 0.04, 30)]:
            name = f"{stem}_{len(specs):02d}_clashrelief_c{int(cutoff * 10):02d}"
            specs.append((op_clashrelief(workdir, base_gro, name, cutoff, step, cycles), name))

    return specs


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", default=".")
    parser.add_argument("--start-gro", required=True)
    parser.add_argument("--seed-gro", action="append", default=[])
    parser.add_argument("--prefix", default="candidate_repair")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--iterations", type=int, default=5)
    parser.add_argument("--beam-size", type=int, default=5)
    parser.add_argument("--summary-csv", default=None)
    parser.add_argument("--summary-json", default=None)
    args = parser.parse_args()

    workdir = Path(args.workdir).resolve()
    summary_csv = args.summary_csv or f"{args.prefix}_summary.csv"
    summary_json = args.summary_json or f"{args.prefix}_summary.json"
    start = time.time()

    rows: list[dict[str, object]] = []
    all_metrics: dict[str, Metrics] = {}
    initial_gros = [args.start_gro] + list(args.seed_gro)
    beam: list[Metrics] = []
    best: Metrics | None = None

    for idx, gro in enumerate(initial_gros):
        if not (workdir / gro).exists():
            continue
        metrics = evaluate(workdir, gro, f"{args.prefix}_seed{idx:02d}", args.jobs, "seed", "seed")
        all_metrics[gro] = metrics
        beam.append(metrics)
        rows.append(metric_row(0, metrics, metrics.accepted_premin))
    beam.sort(key=lambda m: m.rank_key)

    for iteration in range(1, args.iterations + 1):
        if beam and beam[0].accepted_premin:
            best = beam[0]
            break
        new_metrics: list[Metrics] = []
        for base_index, base in enumerate(beam[: args.beam_size]):
            for out_gro, op_name in generate_candidates(workdir, base, iteration, base_index, args.prefix, args.jobs):
                if not (workdir / out_gro).exists() or out_gro in all_metrics:
                    continue
                metrics = evaluate(workdir, out_gro, f"{op_name}_qc", args.jobs, base.gro, op_name)
                all_metrics[out_gro] = metrics
                new_metrics.append(metrics)
                rows.append(metric_row(iteration, metrics, metrics.accepted_premin))
                write_rows(workdir / summary_csv, rows)
                if metrics.accepted_premin:
                    best = metrics
                    break
            if best is not None:
                break
        if best is not None:
            break
        if not new_metrics:
            break
        combined = {m.gro: m for m in [*beam, *new_metrics]}
        beam = sorted(combined.values(), key=lambda m: m.rank_key)[: args.beam_size]
        print("BEAM", iteration, [(m.gro, m.rank_key) for m in beam], flush=True)

    if best is None and beam:
        best = sorted(beam, key=lambda m: m.rank_key)[0]
    write_rows(workdir / summary_csv, rows)
    summary = {
        "start_gro": args.start_gro,
        "seed_gro": args.seed_gro,
        "best_gro": None if best is None else best.gro,
        "accepted_premin": False if best is None else best.accepted_premin,
        "best_metrics": None if best is None else metric_row(-1, best, best.accepted_premin),
        "iterations": args.iterations,
        "beam_size": args.beam_size,
        "elapsed_s": time.time() - start,
        "summary_csv": summary_csv,
    }
    (workdir / summary_json).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)
    raise SystemExit(0 if best is not None and best.accepted_premin else 2)


if __name__ == "__main__":
    main()
