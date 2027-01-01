#!/usr/bin/env python3
"""Run independent E. coli DHFR CUDA trajectories one at a time.

Each trajectory completes before the next starts, so state.csv/done.json can
be inspected after every run. Uses the same runner as the CUDA benchmark.
"""
from __future__ import annotations
import argparse, json, subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", nargs="+", type=int, required=True)
    ap.add_argument("--production-ps", type=float, default=100000.0)
    ap.add_argument("--equil-ps", type=float, default=20.0)
    ap.add_argument("--outroot", default=str(HERE / "new_md"))
    ap.add_argument("--tag", default="amber14")
    args = ap.parse_args()
    root = Path(args.outroot)
    manifest = root / "sequential_queue_status.json"
    records = []
    for seed in args.seeds:
        outdir = root / f"ecoli_3dau_{args.tag}_seed{seed}_100ns"
        cmd = [sys.executable, str(HERE / "run_e_coli_dhfr_cuda.py"), "--outdir", str(outdir),
               "--seed", str(seed), "--production-ps", str(args.production_ps), "--equil-ps", str(args.equil_ps),
               "--state-ps", "10", "--dcd-ps", "100", "--platform", "CUDA", "--precision", "mixed"]
        rec = {"seed": seed, "outdir": str(outdir), "status": "running", "started_epoch": time.time()}
        records.append(rec)
        manifest.write_text(json.dumps({"order": args.seeds, "current": seed, "records": records}, indent=2), encoding="utf-8")
        print(time.strftime("%H:%M:%S"), "START sequential seed", seed, str(outdir), flush=True)
        rc = subprocess.run(cmd).returncode
        rec["returncode"] = rc; rec["finished_epoch"] = time.time()
        rec["status"] = "completed" if rc == 0 and (outdir / "done.json").exists() else "failed"
        manifest.write_text(json.dumps({"order": args.seeds, "current": seed, "records": records}, indent=2), encoding="utf-8")
        print(time.strftime("%H:%M:%S"), "END seed", seed, rec["status"], "rc", rc, flush=True)
        if rec["status"] != "completed":
            raise SystemExit(f"queue stopping after failed seed {seed}")
    manifest.write_text(json.dumps({"order": args.seeds, "current": None, "records": records}, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
