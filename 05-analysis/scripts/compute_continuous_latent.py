#!/usr/bin/env python3
"""Compute matched-P continuous ENSEMBITS latent divergence BW_z for P100 ensembles.

For each chain and R1-R3: encode 10 random 50-frame halves with the reported
model's set encoder (pre-quantization 128-D latent z). B is mean distance
between half-ensemble latents from different replicas; W is mean distance
between paired halves within the same replica; BW_z=B/W.
"""
from __future__ import annotations
import argparse, json, sys, time
from pathlib import Path
import numpy as np, pandas as pd, torch

ROOT = Path(__file__).resolve().parents[2]
WS = ROOT.parent
SIB = WS / "microenv-precursor-transitions"
if not SIB.exists():
    SIB = WS / "ARCHIVE" / "microenv-precursor-transitions"
REPO = SIB / "tools" / "Ensembits_release"
sys.path.insert(0, str(REPO))
from ensembits.descriptor import _descriptor
from ensembits.featurize import load_model


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chains", nargs="+", required=True)
    ap.add_argument("--bb-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--splits", type=int, default=10)
    ap.add_argument("--seed-base", type=int, default=20270500)
    args = ap.parse_args()
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    ens = load_model(REPO / "ckpt" / "bioemu_cath_misato_lam10", device=device)
    model = ens.model
    model.eval()
    bbdir, outdir = Path(args.bb_dir), Path(args.out_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    summary = {}
    for ci, chain in enumerate(args.chains):
        Hs_all = []
        for rep in (1, 2, 3):
            coords = np.load(bbdir / f"{chain}_R{rep}_100ns_p100_bb.npy")
            with torch.no_grad():
                desc = _descriptor(torch.from_numpy(coords), device, convention=ens.dihedral_convention, chain_break_cutoff=ens.chain_break_cutoff).to(device)
                mu = torch.as_tensor(ens.mean, dtype=desc.dtype, device=device)
                sd = torch.as_tensor(ens.std, dtype=desc.dtype, device=device)
                desc = ((desc - mu) / sd).transpose(0, 1).contiguous()
                rng = np.random.default_rng(args.seed_base + 100 * rep + 17 * ci)
                zh = []
                for s in range(args.splits):
                    perm = rng.permutation(100)
                    z0 = model.encoder(desc[:, perm[:50], :].contiguous()).float().cpu().numpy()
                    z1 = model.encoder(desc[:, perm[50:], :].contiguous()).float().cpu().numpy()
                    zh.append(np.stack([z0, z1], axis=1))  # L,2,128
                Hs_all.append(np.stack(zh, axis=0))  # K,L,2,128
            print(chain, "R", rep, "encoded", flush=True)
        H = np.stack(Hs_all)  # 3,K,L,2,128
        L = H.shape[2]
        W = np.mean(np.linalg.norm(H[..., 0, :] - H[..., 1, :], axis=-1), axis=(0, 1))
        Hs = H.transpose(0, 1, 3, 2, 4).reshape(3, H.shape[1] * H.shape[3], L, 128)
        B = np.zeros(L)
        for a, b in ((0, 1), (0, 2), (1, 2)):
            diff = Hs[a][:, None, :, :] - Hs[b][None, :, :, :]
            B += np.linalg.norm(diff, axis=-1).mean(axis=(0, 1))
        B /= 3.0
        resids = np.load(bbdir / f"{chain}_R1_resids.npy") if (bbdir / f"{chain}_R1_resids.npy").exists() else np.arange(1, L + 1)
        resnames = np.load(bbdir / f"{chain}_R1_resnames.npy") if (bbdir / f"{chain}_R1_resnames.npy").exists() else np.array(["UNK"] * L)
        df = pd.DataFrame({"chain": chain, "residue_index": np.arange(L), "resid": resids, "resname": resnames, "B_z_half_matchedP": B, "W_z": W, "BW_z": B / np.where(W > 0, W, np.nan)})
        df.to_csv(outdir / f"{chain}_continuous_latent.csv", index=False)
        summary[chain] = {"n": int(L), "BW_z_median": float(df.BW_z.median()), "BW_z_q90": float(df.BW_z.quantile(.9)), "top10": df.nlargest(10, "BW_z")[["resid", "resname", "BW_z"]].to_dict("records")}
        print(chain, json.dumps(summary[chain]), flush=True)
    (outdir / "continuous_latent_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
