#!/usr/bin/env python3
"""Write a diagnostic topology with too-close [ pairs ] entries removed."""

from __future__ import annotations

import argparse
import math
from pathlib import Path


def parse_gro(path: Path) -> tuple[dict[int, tuple[float, float, float]], tuple[float, float, float]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    n_atoms = int(lines[1].strip())
    coords: dict[int, tuple[float, float, float]] = {}
    for idx, line in enumerate(lines[2 : 2 + n_atoms], start=1):
        coords[idx] = (float(line[20:28]), float(line[28:36]), float(line[36:44]))
    box_items = [float(item) for item in lines[2 + n_atoms].split()[:3]]
    return coords, (box_items[0], box_items[1], box_items[2])


def mic_distance(a: tuple[float, float, float], b: tuple[float, float, float], box: tuple[float, float, float]) -> float:
    total = 0.0
    for axis in range(3):
        delta = a[axis] - b[axis]
        if box[axis] > 0:
            delta -= round(delta / box[axis]) * box[axis]
        total += delta * delta
    return math.sqrt(total)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--top", required=True)
    parser.add_argument("--gro", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--threshold-a", type=float, default=1.2)
    args = parser.parse_args()

    coords, box = parse_gro(Path(args.gro))
    threshold_nm = args.threshold_a / 10.0
    in_pairs = False
    removed: list[tuple[int, int, float, str]] = []
    output: list[str] = []
    for line in Path(args.top).read_text(encoding="utf-8", errors="ignore").splitlines():
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            in_pairs = stripped.strip("[]").strip() == "pairs"
            output.append(line)
            continue
        if in_pairs and stripped and not stripped.startswith(";"):
            fields = stripped.split()
            if len(fields) >= 3:
                try:
                    ai = int(fields[0])
                    aj = int(fields[1])
                except ValueError:
                    output.append(line)
                    continue
                distance_nm = mic_distance(coords[ai], coords[aj], box)
                if distance_nm < threshold_nm:
                    removed.append((ai, aj, distance_nm * 10.0, line))
                    continue
        output.append(line)

    Path(args.out).write_text("\n".join(output) + "\n", encoding="utf-8")
    with Path(args.report).open("w", encoding="utf-8") as handle:
        handle.write("ai\taj\tdistance_A\tline\n")
        for ai, aj, distance_a, line in removed:
            handle.write(f"{ai}\t{aj}\t{distance_a:.6f}\t{line.strip()}\n")
    print(f"removed_pairs={len(removed)} threshold_A={args.threshold_a} out={args.out}")


if __name__ == "__main__":
    main()
