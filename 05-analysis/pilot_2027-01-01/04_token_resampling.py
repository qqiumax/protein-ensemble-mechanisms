#!/usr/bin/env python3
"""Repeated random balanced splits to estimate ENSEMBITS token reliability.

For each of six pilot ensembles, draw 10 seeded random 45/45 frame splits and
tokenize both halves. The paired-half agreement frequency per residue is a
sampling-stability estimate; no new biological data are generated.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WS = ROOT.parent
REPO = WS / "microenv-precursor-transitions" / "tools" / "Ensembits_release"
sys.path.insert(0, str(REPO))
from ensembits.descriptor import _descriptor  # noqa: E402
from ensembits.featurize import load_model  # noqa: E402

BB = ROOT / "04-data" / "derived" / "pilot_backbone"
OUT = HERE / "tokens_resplit"
OUT.mkdir(exist_ok=True)
N_SPLITS = 10
HALF = 45


def tokenize(ens, coords: np.ndarray, device: str) -> np.ndarray:
    with torch.no_grad():
        desc = _descriptor(torch.from_numpy(coords), device,
                           convention=ens.dihedral_convention,
                           chain_break_cutoff=ens.chain_break_cutoff).to(device)
        mu = torch.as_tensor(ens.mean, dtype=desc.dtype, device=device)
        sd = torch.as_tensor(ens.std, dtype=desc.dtype, device=device)
        desc = ((desc - mu) / sd).transpose(0, 1).contiguous()
        tok_all = np.stack([t.cpu().numpy() for t in ens.model.encode_all(desc)], axis=-1).astype(np.int64)
    return tok_all  # (L,3)


def main() -> None:
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    ens = load_model(REPO / "ckpt" / "bioemu_cath_misato_lam10", device=device)
    for prot in ("2qev_A", "3mx7_A"):
        for rep in (1, 2, 3):
            t0 = time.time()
            coords = np.load(BB / f"{prot}_R{rep}_baseline90_bb.npy")
            assert coords.shape[0] == 90
            rng = np.random.default_rng(20270101 + 100 * rep + (0 if prot.startswith("2") else 10))
            toks = np.empty((N_SPLITS, 2, coords.shape[1], 3), dtype=np.int16)
            for s in range(N_SPLITS):
                perm = rng.permutation(len(coords))
                toks[s, 0] = tokenize(ens, np.ascontiguousarray(coords[perm[:HALF]]), device)
                toks[s, 1] = tokenize(ens, np.ascontiguousarray(coords[perm[HALF:]]), device)
            np.savez_compressed(OUT / f"{prot}_R{rep}_resplit.npz", tokens=toks, seed=np.int64(20270101 + 100 * rep + (0 if prot.startswith("2") else 10)))
            for lev in (0, 1, 2):
                agree = (toks[:, 0, :, lev] == toks[:, 1, :, lev]).mean(axis=0)
                print(f"{prot} R{rep} L{lev}: mean split agreement {agree.mean():.3f}; residues always stable {(agree == 1).sum()}/{len(agree)}", flush=True)
            print(f"  elapsed {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
