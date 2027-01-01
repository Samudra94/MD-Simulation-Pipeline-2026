#!/usr/bin/env python3
"""
monitor_queue.py — Live GROMACS GPU Queue Monitor (v2.0.0)

Reads exact 'Started mdrun on rank 0 ...' timestamps from md.log (never inode ctime!)
to report accurate ns/day, ETA, LINCS WARNING counts, and GPU telemetry.
"""
from __future__ import annotations

import argparse
import datetime
import json
import os
import re
import subprocess


def parse_md_status(wdir: str, name: str, target_ns: float = 100.0) -> str:
    done = os.path.exists(os.path.join(wdir, f"DONE_{name}.flag"))
    log_p = os.path.join(wdir, "md.log")
    if done:
        return f"  [DONE]    {name:24s} — complete ({target_ns:.1f} ns + post-proc)"
    if not os.path.exists(log_p):
        return f"  [QUEUED]  {name:24s}"
    txt = open(log_p, encoding="utf-8", errors="ignore").read()
    lincs = len(re.findall(r"LINCS WARNING", txt))
    steps = re.findall(r"^\s+(\d+)\s+([\d.]+)$", txt, re.M)
    st_m = re.findall(r"Started mdrun on rank 0 (.+)", txt)
    if not steps:
        return f"  [INIT]    {name:24s} — starting | LINCS={lincs}"
    step, t_ps = int(steps[-1][0]), float(steps[-1][1])
    ns = t_ps / 1000.0
    spd_s, eta_s = "n/a", "n/a"
    if "Finished mdrun" in txt:
        perf = re.findall(r"Performance:\s+([\d.]+)", txt)
        if perf:
            spd_s = f"{float(perf[-1]):.1f} ns/day"
        return f"  [POST]    {name:24s} — {ns:.2f}/{target_ns:.2f} ns | LINCS={lincs} | {spd_s}"
    if st_m:
        try:
            t0 = datetime.datetime.strptime(st_m[-1].strip(), "%a %b %d %H:%M:%S %Y")
            el_h = max((datetime.datetime.now() - t0).total_seconds() / 3600.0, 1e-6)
            spd = ns / el_h * 24.0
            eta = max(0.0, (target_ns - ns) / (spd / 24.0)) if spd > 0 else 0.0
            spd_s, eta_s = f"{spd:.1f} ns/day", f"~{eta:.1f} h"
        except ValueError:
            pass
    return (
        f"  [RUNNING] {name:24s} — {ns:6.2f} / {target_ns:.2f} ns ({100*ns/target_ns:5.1f}%) "
        f"| step={step:,} | LINCS={lincs} | {spd_s} | ETA {eta_s}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Live status monitor for 02_gpu_queue_orchestrator.py.")
    parser.add_argument("--config", required=True, help="Path to JSON queue config file")
    args = parser.parse_args()

    cfg = json.load(open(args.config, encoding="utf-8"))
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"=== GROMACS GPU QUEUE STATUS ({now}) ===")
    try:
        smi = subprocess.run(
            ["nvidia-smi", "--query-gpu=utilization.gpu,memory.used,memory.total,temperature.gpu", "--format=csv,noheader"],
            capture_output=True, text=True, timeout=5,
        )
        if smi.returncode == 0:
            print(f"GPU: {smi.stdout.strip()}")
    except Exception:
        pass
    print()
    target_ns = float(cfg.get("target_ns", 100.0))
    for spec in cfg["systems"]:
        print(parse_md_status(spec["dir"], spec["name"], float(spec.get("target_ns", target_ns))))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
