#!/usr/bin/env python3
from __future__ import annotations

import argparse
import re
from datetime import datetime, timedelta
from pathlib import Path


CHECKPOINT_RE = re.compile(
    r"Writing checkpoint, step\s+(\d+) at "
    r"([A-Z][a-z]{2} [A-Z][a-z]{2}\s+\d+ \d{2}:\d{2}:\d{2} \d{4})"
)
STEP_RE = re.compile(r"^\s+(\d+)\s+\d+(?:\.\d+)?\s*$", re.MULTILINE)


def main() -> None:
    parser = argparse.ArgumentParser(description="Show progress from a GROMACS log")
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--target-step", type=int, required=True)
    args = parser.parse_args()

    text = args.log.read_text(encoding="utf-8", errors="replace")
    checkpoints = [
        (int(step), datetime.strptime(timestamp, "%a %b %d %H:%M:%S %Y"))
        for step, timestamp in CHECKPOINT_RE.findall(text)
    ]
    steps = [int(value) for value in STEP_RE.findall(text)]
    current = max(steps[-20:] + ([checkpoints[-1][0]] if checkpoints else []), default=0)
    percent = 100.0 * current / args.target_step

    rate = None
    if len(checkpoints) >= 2:
        step_delta = checkpoints[-1][0] - checkpoints[-2][0]
        seconds = (checkpoints[-1][1] - checkpoints[-2][1]).total_seconds()
        if step_delta > 0 and seconds > 0:
            rate = step_delta / seconds

    now = datetime.now()
    if rate:
        eta = now + timedelta(seconds=max(args.target_step - current, 0) / rate)
        rate_text = f"{rate:,.0f} steps/s"
        eta_text = eta.strftime("%Y-%m-%d %H:%M:%S")
    else:
        rate_text = "waiting for two checkpoint samples"
        eta_text = "unknown"

    print(f"checked: {now:%Y-%m-%d %H:%M:%S}")
    print(f"step:    {current:,} / {args.target_step:,} ({percent:.2f}%)")
    print(f"rate:    {rate_text}")
    print(f"ETA:     {eta_text}")


if __name__ == "__main__":
    main()
