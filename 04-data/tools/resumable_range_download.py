#!/usr/bin/env python3
"""Resumable parallel HTTP Range downloader for ATLAS archives.

Each chunk is fetched by an independent curl.exe process. If a chunk is
partially present, a Range request resumes from its current length and the
received suffix is appended. Completed chunks are assembled and SHA-256 is
recorded. Designed for a slow server where single-stream downloads are
impractical but many short range connections work.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import os
import shutil
import subprocess
import threading
import time
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--url", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--size", required=True, type=int)
    ap.add_argument("--chunk-mb", type=float, default=4.0)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--max-time", type=int, default=900)
    ap.add_argument("--retries", type=int, default=12)
    args = ap.parse_args()
    curl = shutil.which("curl") or shutil.which("curl.exe")
    if not curl:
        raise SystemExit("curl not found")
    out = Path(args.out)
    parts = Path(str(out) + ".parts")
    parts.mkdir(parents=True, exist_ok=True)
    chunk = int(args.chunk_mb * 1024 * 1024)
    tasks = []
    i = 0
    for start in range(0, args.size, chunk):
        end = min(start + chunk - 1, args.size - 1)
        tasks.append((i, start, end))
        i += 1
    lock = threading.Lock()
    done = [0]
    completed_bytes = [0]
    t0 = time.time()
    print(f"resume download: {args.size} bytes, {len(tasks)} parts, {args.workers} workers", flush=True)

    def fetch(item):
        idx, start, end = item
        expected = end - start + 1
        part = parts / f"part_{idx:05d}"
        if part.exists() and part.stat().st_size > expected:
            part.unlink()
        have = part.stat().st_size if part.exists() else 0
        last_err = ""
        attempts = 0
        while have < expected:
            attempts += 1
            if attempts > args.retries:
                raise RuntimeError(f"part {idx}: have {have}/{expected} after {args.retries} attempts: {last_err}")
            tail = parts / f"part_{idx:05d}.tail"
            if tail.exists():
                tail.unlink()
            rs, re = start + have, end
            cmd = [curl, "-sS", "-L", "--max-time", str(args.max_time), "-r", f"{rs}-{re}", "-o", str(tail), args.url]
            r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, timeout=args.max_time + 90)
            got = tail.stat().st_size if tail.exists() else 0
            if got > 0:
                remaining = expected - have
                take = min(got, remaining)
                with open(tail, "rb") as src, open(part, "ab") as dst:
                    remaining_copy = take
                    while remaining_copy:
                        buf = src.read(min(1024 * 1024, remaining_copy))
                        if not buf:
                            break
                        dst.write(buf)
                        remaining_copy -= len(buf)
                have = part.stat().st_size
            last_err = (r.stderr or b"").decode("utf-8", "replace")[-200:]
            if have < expected:
                time.sleep(min(2 * attempts, 10))
        if tail.exists():
            tail.unlink()
        with lock:
            done[0] += 1
            completed_bytes[0] += expected
            if done[0] % 4 == 0 or done[0] == len(tasks):
                el = max(time.time() - t0, 1e-6)
                print(f"{done[0]}/{len(tasks)} parts, {completed_bytes[0]/1e6:.1f}/{args.size/1e6:.1f} MB, {completed_bytes[0]/1e6/el:.3f} MB/s, elapsed {el:.0f}s", flush=True)
        return True

    with cf.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(fetch, t) for t in tasks]
        for f in cf.as_completed(futs):
            f.result()
    # Assembly + hash.
    out.parent.mkdir(parents=True, exist_ok=True)
    h = hashlib.sha256()
    total = 0
    with open(out, "wb") as dst:
        for idx, start, end in tasks:
            part = parts / f"part_{idx:05d}"
            expected = end - start + 1
            if part.stat().st_size != expected:
                raise RuntimeError(f"bad part {idx} at assembly")
            with open(part, "rb") as src:
                while True:
                    buf = src.read(8 * 1024 * 1024)
                    if not buf:
                        break
                    dst.write(buf)
                    h.update(buf)
                    total += len(buf)
    if total != args.size:
        raise RuntimeError(f"assembled {total} != {args.size}")
    digest = h.hexdigest()
    out.with_suffix(out.suffix + ".sha256").write_text(f"{digest}  {out.name}\n", encoding="utf-8")
    print(f"assembled {out} bytes={total} sha256={digest}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
