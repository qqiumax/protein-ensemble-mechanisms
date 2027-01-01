#!/usr/bin/env python3
"""Methods-development check: ENSEMBITS tokens from 1-ns-spaced frames over full 100 ns.

Pilot only. 100 frames at 1,2,...,100 ns per replica (excludes t=0).
For each replica: full token plus 10 seeded random balanced 50/50 splits.
Primary rDET rule: in every replica all 10 splits agree and full token equals
the modal half token; the three full replica tokens are not all equal.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import mdtraj as md
import numpy as np
import torch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WS = ROOT.parent
RAW = WS / "microenv-precursor-transitions" / "04-data" / "raw" / "atlas" / "extracted"
REPO = WS / "microenv-precursor-transitions" / "tools" / "Ensembits_release"
sys.path.insert(0, str(REPO))
from ensembits.descriptor import _descriptor  # noqa: E402
from ensembits.featurize import load_model  # noqa: E402

BB = ROOT / "04-data" / "derived" / "pilot_backbone_full100"
OUT = HERE / "full100_tokens"
BB.mkdir(parents=True, exist_ok=True)
OUT.mkdir(exist_ok=True)
N_SPLITS = 10


def tokenize(ens, coords: np.ndarray, device: str) -> np.ndarray:
    with torch.no_grad():
        desc = _descriptor(torch.from_numpy(coords), device, convention=ens.dihedral_convention,
                           chain_break_cutoff=ens.chain_break_cutoff).to(device)
        mu = torch.as_tensor(ens.mean, dtype=desc.dtype, device=device)
        sd = torch.as_tensor(ens.std, dtype=desc.dtype, device=device)
        desc = ((desc - mu) / sd).transpose(0, 1).contiguous()
        return np.stack([t.cpu().numpy() for t in ens.model.encode_all(desc)], axis=-1).astype(np.int16)


def main() -> None:
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    ens = load_model(REPO / "ckpt" / "bioemu_cath_misato_lam10", device=device)
    for prot in ("2qev_A", "3mx7_A"):
        for rep in (1, 2, 3):
            bb_file = BB / f"{prot}_R{rep}_100ns_p100_bb.npy"
            if not bb_file.exists():
                top = md.load_xtc(str(RAW / prot / f"{prot}_prod_R{rep}_fit.xtc"), top=str(RAW / prot / f"{prot}.pdb"))
                times = top.time
                idx = np.array([int(np.argmin(np.abs(times - t))) for t in np.arange(1000.0, 100001.0, 1000.0)])
                assert len(idx) == 100 and np.allclose(times[idx], np.arange(1000.0, 100001.0, 1000.0))
                sub = top[idx]
                ids = {a: np.array([atom.index for atom in sub.topology.atoms if atom.name == a and atom.residue.is_protein]) for a in ("N", "CA", "C")}
                xyz = sub.xyz * 10.0
                coords = np.stack([xyz[:, ids["N"]], xyz[:, ids["CA"]], xyz[:, ids["C"]]], axis=2).astype(np.float32)
                np.save(bb_file, coords)
                np.save(BB / f"{prot}_R{rep}_100ns_times_ps.npy", times[idx])
            coords = np.load(bb_file)
            t0 = time.time()
            full = tokenize(ens, np.ascontiguousarray(coords), device)
            rng = np.random.default_rng(20270102 + 100 * rep + (0 if prot.startswith("2") else 10))
            halves = np.empty((N_SPLITS, 2, coords.shape[1], 3), dtype=np.int16)
            for s in range(N_SPLITS):
                perm = rng.permutation(100)
                halves[s, 0] = tokenize(ens, np.ascontiguousarray(coords[perm[:50]]), device)
                halves[s, 1] = tokenize(ens, np.ascontiguousarray(coords[perm[50:]]), device)
            np.savez_compressed(OUT / f"{prot}_R{rep}_full100.npz", full=full, halves=halves)
            agree = (halves[:, 0, :, 0] == halves[:, 1, :, 0]).mean(axis=0)
            print(f"{prot} R{rep}: L0 mean split agreement {agree.mean():.3f}; always stable {(agree == 1).sum()}/{len(agree)}; elapsed {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
