#!/usr/bin/env python3
"""Run multiple 20260702-style 2C crosslink insertion replicas.

This batches the insertion + pdb2gmx stage starting from
20260702/dry_membrane_candidate_source/common_uncrosslinked.gro.
Each sample uses the same 20260702 production selector parameters and a
different crosslink-selection seed.
"""
from __future__ import annotations

import argparse
import concurrent.futures as futures
import csv
import os
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path


PARAMS_20260702_X120 = [
    "--n_links", "120",
    "--min_A", "17.0",
    "--max_A", "50.0",
    "--min_sep", "3",
    "--threshold_nm", "0.01",
    "--selection", "balanced",
    "--seq_bin_size", "30",
    "--xy_bins", "5",
    "--z_bins", "6",
    "--balance_pool", "8000",
    "--min_center_A", "4.0",
    "--hard_chain_quota",
    "--max_xy_per_bin", "9",
    "--min_z_per_bin", "16",
    "--max_z_per_bin", "24",
    "--max_pair_count", "5",
    "--min_pair_coverage", "40",
    "--min_partner_degree", "7",
    "--max_seq_per_chain_bin", "7",
    "--quota_trials", "40",
    "--quota_jitter", "0.65",
    "--xy_weight", "3.0",
    "--z_weight", "3.0",
    "--pair_weight", "5.0",
    "--pair_coverage_weight", "2.0",
    "--cluster_weight", "2.0",
]


@dataclass
class SampleResult:
    sample: str
    seed: int
    status: str
    returncode: int
    elapsed_s: float
    selected_links: int
    candidate_pairs: int
    linking_count: int
    expected_linking: int
    pdb2gmx_ok: bool
    fatal_count: int
    conf_atoms: int
    top_atoms: int
    message: str


def run_checked(cmd: list[str], cwd: Path | None = None) -> None:
    subprocess.run(cmd, cwd=cwd, check=True)


def prepare_common(args: argparse.Namespace, common_dir: Path) -> None:
    common_dir.mkdir(parents=True, exist_ok=True)
    main_pdb = common_dir / "main_chains.pdb"
    if main_pdb.exists() and not args.force_prepare:
        return
    cmd = [
        sys.executable,
        str(Path("pe_cc_smoke") / "prepare_20260702_xlink_probe.py"),
        "--source-dir",
        args.source_dir,
        "--make-script",
        args.make_script,
        "--pipeline",
        args.pipeline,
        "--outdir",
        str(common_dir),
        "--crosslinker-length",
        str(args.crosslinker_length),
        "--residues-per-chain",
        str(args.residues_per_chain),
    ]
    run_checked(cmd)


def copy_common_to_sample(common_dir: Path, sample_dir: Path) -> None:
    sample_dir.mkdir(parents=True, exist_ok=True)
    for name in [
        "main_chains.pdb",
        "2C.pdb",
        "CL.pdb",
        "xlink_full_pipeline.py",
        "specbond.dat",
        "residuetypes.dat",
    ]:
        shutil.copy2(common_dir / name, sample_dir / name)
    shutil.copytree(common_dir / "10Q5.ff", sample_dir / "10Q5.ff", dirs_exist_ok=True)


def parse_int_regex(pattern: str, text: str, default: int = 0) -> int:
    match = re.search(pattern, text)
    return int(match.group(1)) if match else default


def count_conf_atoms(conf_gro: Path) -> int:
    if not conf_gro.exists():
        return 0
    lines = conf_gro.read_text(errors="replace").splitlines()
    if len(lines) < 2:
        return 0
    try:
        return int(lines[1].strip())
    except ValueError:
        return 0


def count_top_atoms(topol: Path) -> int:
    if not topol.exists():
        return 0
    count = 0
    in_atoms = False
    for line in topol.read_text(errors="replace").splitlines():
        stripped = line.strip()
        if stripped.startswith("["):
            in_atoms = stripped.lower().startswith("[ atoms")
            continue
        if in_atoms and stripped and not stripped.startswith(";"):
            count += 1
    return count


def summarize_sample(sample_dir: Path, sample_name: str, seed: int, returncode: int, elapsed_s: float) -> SampleResult:
    run_log = sample_dir / "xlink_run.log"
    pdb_log = sample_dir / "pdb2gmx.log"
    run_text = run_log.read_text(errors="replace") if run_log.exists() else ""
    pdb_text = pdb_log.read_text(errors="replace") if pdb_log.exists() else ""
    selected = parse_int_regex(r"Selected\s+(\d+)\s+balanced pairs", run_text)
    candidates = parse_int_regex(r"Candidate pairs in window:\s+(\d+)", run_text)
    linking_count = len(re.findall(r"^Linking\s+", pdb_text, flags=re.M))
    fatal_count = len(re.findall(r"Fatal error", pdb_text))
    expected = selected * 4 if selected else 0
    conf_atoms = count_conf_atoms(sample_dir / "conf.gro")
    top_atoms = count_top_atoms(sample_dir / "topol.top")
    pdb2gmx_ok = (
        returncode == 0
        and fatal_count == 0
        and selected == 120
        and linking_count == expected
        and conf_atoms > 0
        and top_atoms > 0
        and conf_atoms == top_atoms
    )
    status = "ok" if pdb2gmx_ok else "fail"
    msg = ""
    if returncode != 0:
        msg = f"pipeline_returncode={returncode}"
    elif fatal_count:
        msg = f"pdb2gmx_fatal_count={fatal_count}"
    elif selected != 120:
        msg = f"selected={selected}"
    elif linking_count != expected:
        msg = f"linking_count={linking_count}, expected={expected}"
    elif conf_atoms != top_atoms:
        msg = f"conf_atoms={conf_atoms}, top_atoms={top_atoms}"
    return SampleResult(
        sample=sample_name,
        seed=seed,
        status=status,
        returncode=returncode,
        elapsed_s=elapsed_s,
        selected_links=selected,
        candidate_pairs=candidates,
        linking_count=linking_count,
        expected_linking=expected,
        pdb2gmx_ok=pdb2gmx_ok,
        fatal_count=fatal_count,
        conf_atoms=conf_atoms,
        top_atoms=top_atoms,
        message=msg,
    )


def run_one(index: int, args: argparse.Namespace, common_dir: Path, batch_dir: Path) -> SampleResult:
    sample_name = f"sample_{index:02d}"
    sample_dir = batch_dir / sample_name
    seed = args.seed_base + index * args.seed_step
    if (sample_dir / "batch_done.flag").exists() and not args.force:
        return summarize_sample(sample_dir, sample_name, seed, 0, 0.0)
    copy_common_to_sample(common_dir, sample_dir)
    cmd = [
        sys.executable,
        "xlink_full_pipeline.py",
        "--main",
        "main_chains.pdb",
        "--template",
        "2C.pdb",
        "--seed",
        str(seed),
        *PARAMS_20260702_X120,
    ]
    if args.no_gmx_post:
        cmd.append("--no_gmx_post")
    start = time.time()
    with (sample_dir / "xlink_run.log").open("w", encoding="utf-8") as log:
        log.write("COMMAND " + " ".join(cmd) + "\n")
        log.flush()
        proc = subprocess.run(
            cmd,
            cwd=sample_dir,
            stdout=log,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=args.timeout_s,
        )
    elapsed = time.time() - start
    result = summarize_sample(sample_dir, sample_name, seed, proc.returncode, elapsed)
    if result.status == "ok":
        (sample_dir / "batch_done.flag").write_text("ok\n", encoding="utf-8")
    return result


def write_summary(path: Path, results: list[SampleResult]) -> None:
    fields = [
        "sample",
        "seed",
        "status",
        "returncode",
        "elapsed_s",
        "selected_links",
        "candidate_pairs",
        "linking_count",
        "expected_linking",
        "pdb2gmx_ok",
        "fatal_count",
        "conf_atoms",
        "top_atoms",
        "message",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for result in sorted(results, key=lambda r: r.sample):
            row = result.__dict__.copy()
            row["elapsed_s"] = f"{result.elapsed_s:.3f}"
            writer.writerow(row)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-dir", default="xlink50_parallel_20260704")
    parser.add_argument("--source-dir", default="20260702/dry_membrane_candidate_source")
    parser.add_argument("--make-script", default="20260702/make_dry_membrane.sh")
    parser.add_argument("--pipeline", default="20260702/xlink_full_pipeline_v5.py")
    parser.add_argument("--crosslinker-length", type=int, default=5)
    parser.add_argument("--residues-per-chain", type=int, default=150)
    parser.add_argument("--samples", type=int, default=50)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--seed-base", type=int, default=704000)
    parser.add_argument("--seed-step", type=int, default=7919)
    parser.add_argument("--timeout-s", type=int, default=1800)
    parser.add_argument("--no-gmx-post", action="store_true")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--force-prepare", action="store_true")
    args = parser.parse_args()

    batch_dir = Path(args.batch_dir)
    common_dir = batch_dir / "_common"
    prepare_common(args, common_dir)
    results: list[SampleResult] = []
    with futures.ProcessPoolExecutor(max_workers=args.jobs) as pool:
        future_map = {
            pool.submit(run_one, index, args, common_dir, batch_dir): index
            for index in range(args.samples)
        }
        for fut in futures.as_completed(future_map):
            index = future_map[fut]
            try:
                result = fut.result()
            except subprocess.TimeoutExpired as exc:
                result = SampleResult(
                    sample=f"sample_{index:02d}",
                    seed=args.seed_base + index * args.seed_step,
                    status="timeout",
                    returncode=124,
                    elapsed_s=float(args.timeout_s),
                    selected_links=0,
                    candidate_pairs=0,
                    linking_count=0,
                    expected_linking=0,
                    pdb2gmx_ok=False,
                    fatal_count=0,
                    conf_atoms=0,
                    top_atoms=0,
                    message=f"timeout after {exc.timeout}s",
                )
            except Exception as exc:  # noqa: BLE001 - batch runner should report all sample failures
                result = SampleResult(
                    sample=f"sample_{index:02d}",
                    seed=args.seed_base + index * args.seed_step,
                    status="error",
                    returncode=1,
                    elapsed_s=0.0,
                    selected_links=0,
                    candidate_pairs=0,
                    linking_count=0,
                    expected_linking=0,
                    pdb2gmx_ok=False,
                    fatal_count=0,
                    conf_atoms=0,
                    top_atoms=0,
                    message=repr(exc),
                )
            results.append(result)
            write_summary(batch_dir / "batch_summary.csv", results)
            print(
                f"{result.sample} seed={result.seed} status={result.status} "
                f"selected={result.selected_links} linking={result.linking_count}/{result.expected_linking} "
                f"atoms={result.conf_atoms}/{result.top_atoms} {result.message}",
                flush=True,
            )
    write_summary(batch_dir / "batch_summary.csv", results)
    ok = sum(1 for r in results if r.status == "ok")
    print(f"SUMMARY ok={ok} fail={len(results)-ok} total={len(results)}")
    print(f"Wrote {batch_dir / 'batch_summary.csv'}")


if __name__ == "__main__":
    main()
