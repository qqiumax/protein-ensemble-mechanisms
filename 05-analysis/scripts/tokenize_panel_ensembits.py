#!/usr/bin/env python3
"""Tokenize full 100-frame ensembles and random half-splits with ENSEMBITS.

Usage:
  python tokenize_panel_ensembits.py --chain 3dau_A --bb-dir ... --out-dir ...

For each R1-R3: full (L,3) RVQ tokens plus K seeded balanced splits
(K,2,L,3). Seeds derive from 20270200 + 100*rep + 17*chain_rank and are
recorded; the same seed logic is used for every chain.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT.parent
SIB = WS / "microenv-precursor-transitions"
if not SIB.exists():
    SIB = WS / "ARCHIVE" / "microenv-precursor-transitions"
REPO = SIB / "tools" / "Ensembits_release"
sys.path.insert(0, str(REPO))
from ensembits.descriptor import _descriptor  # noqa: E402
from ensembits.featurize import load_model  # noqa: E402


def tokenize(ens, coords: np.ndarray, device: str) -> np.ndarray:
    with torch.no_grad():
        desc = _descriptor(torch.from_numpy(np.ascontiguousarray(coords)), device,
                           convention=ens.dihedral_convention, chain_break_cutoff=ens.chain_break_cutoff).to(device)
        mu = torch.as_tensor(ens.mean, dtype=desc.dtype, device=device)
        sd = torch.as_tensor(ens.std, dtype=desc.dtype, device=device)
        desc = ((desc - mu) / sd).transpose(0, 1).contiguous()
        return np.stack([t.cpu().numpy() for t in ens.model.encode_all(desc)], axis=-1).astype(np.int16)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain", required=True)
    ap.add_argument("--rank", type=int, required=True, help="1-based panel_rank for deterministic seed")
    ap.add_argument("--bb-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--model-dir", default=str(REPO / "ckpt" / "bioemu_cath_misato_lam10"))
    ap.add_argument("--splits", type=int, default=10)
    args = ap.parse_args()
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    ens = load_model(args.model_dir, device=device)
    bbdir = Path(args.bb_dir)
    outdir = Path(args.out_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    prov = {"chain": args.chain, "panel_rank": args.rank, "model_dir": args.model_dir, "device": device,
            "n_splits": args.splits, "replicas": {}}
    for rep in (1, 2, 3):
        coords = np.load(bbdir / f"{args.chain}_R{rep}_100ns_p100_bb.npy")
        if coords.shape[0] != 100:
            raise RuntimeError(f"{args.chain} R{rep}: expected 100 frames, got {coords.shape}")
        seed = int(20270200 + 100 * rep + 17 * args.rank)
        rng = np.random.default_rng(seed)
        t0 = time.time()
        full = tokenize(ens, coords, device)
        halves = np.empty((args.splits, 2, coords.shape[1], 3), dtype=np.int16)
        for s in range(args.splits):
            perm = rng.permutation(100)
            halves[s, 0] = tokenize(ens, coords[perm[:50]], device)
            halves[s, 1] = tokenize(ens, coords[perm[50:]], device)
        out = outdir / f"{args.chain}_R{rep}_ensembits_full100.npz"
        np.savez_compressed(out, full=full, halves=halves, seed=np.int64(seed))
        prov["replicas"][f"R{rep}"] = {"seed": seed, "full_shape": list(full.shape), "halves_shape": list(halves.shape),
                                        "elapsed_s": round(time.time() - t0, 2), "npz": str(out)}
        print(args.chain, f"R{rep}", "seed", seed, "full", full.shape, "halves", halves.shape, f"{time.time()-t0:.1f}s", flush=True)
    (outdir / f"{args.chain}_tokenization_provenance.json").write_text(json.dumps(prov, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
