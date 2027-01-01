#!/usr/bin/env python3
"""Explore ENSEMBITS continuous pre-quantization latents on pilot P100 ensembles.

New exploratory readout, distinct from discrete RVQ tokens:
  z_full: encoder latent (128-D) for the full 100-frame ensemble per replica.
  z_halves: latents for 10 random 50-frame halves.
Metrics per residue:
  B_z = mean pairwise distance between replica full latents;
  W_z = mean distance between the two half latents within a replica;
  BW_z = B_z / W_z (continuous replica divergence relative to split noise);
  L0_margin = relative distance gap between nearest and second-nearest L0
              codebook entries for the full latent (small = near boundary).
Pilot only; requires confirmation on new proteins.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import mannwhitneyu, spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WS = ROOT.parent
REPO = WS / "microenv-precursor-transitions" / "tools" / "Ensembits_release"
sys.path.insert(0, str(REPO))
from ensembits.descriptor import _descriptor  # noqa: E402
from ensembits.featurize import load_model  # noqa: E402

BB = ROOT / "04-data" / "derived" / "pilot_backbone_full100"
OUT = HERE / "results"


def main() -> None:
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    ens = load_model(REPO / "ckpt" / "bioemu_cath_misato_lam10", device=device)
    model = ens.model
    model.eval()
    cb = model.vq_levels[0]._effective_codebook().detach().float().cpu().numpy()  # 2048,128
    rows = []
    summary = {}
    for prot in ("2qev_A", "3mx7_A"):
        zfulls, whalfs, margins = [], [], []
        for rep in (1, 2, 3):
            coords = np.load(BB / f"{prot}_R{rep}_100ns_p100_bb.npy")
            with torch.no_grad():
                desc = _descriptor(torch.from_numpy(coords), device, convention=ens.dihedral_convention,
                                   chain_break_cutoff=ens.chain_break_cutoff).to(device)
                mu = torch.as_tensor(ens.mean, dtype=desc.dtype, device=device)
                sd = torch.as_tensor(ens.std, dtype=desc.dtype, device=device)
                desc = ((desc - mu) / sd).transpose(0, 1).contiguous()  # L,P,256
                zf = model.encoder(desc).float().cpu().numpy()  # L,128
                rng = np.random.default_rng(20270300 + 100 * rep + (0 if prot.startswith("2") else 10))
                zh = []
                for s in range(10):
                    perm = rng.permutation(100)
                    d0 = desc[:, perm[:50], :].contiguous()
                    d1 = desc[:, perm[50:], :].contiguous()
                    z0 = model.encoder(d0).float().cpu().numpy()
                    z1 = model.encoder(d1).float().cpu().numpy()
                    zh.append(np.stack([z0, z1], axis=1))
                zh = np.stack(zh, axis=0)  # K,2,L,128
            zfulls.append(zf)
            whalfs.append(zh)
            # Codebook margin for full latent.
            d = np.linalg.norm(zf[:, None, :] - cb[None, :, :], axis=2)  # L,2048
            part = np.partition(d, 2, axis=1)[:, :2]
            d1, d2 = part[:, 0], part[:, 1]
            margins.append((d2 - d1) / (d1 + d2 + 1e-12))
            print(prot, "R", rep, "z", zf.shape, "half latents", zh.shape, flush=True)
        Z = np.stack(zfulls)  # 3,L,128
        H = np.stack(whalfs)  # 3,K,2,L,128
        L = Z.shape[1]
        B = np.mean([np.linalg.norm(Z[a] - Z[b], axis=-1) for a, b in ((0, 1), (0, 2), (1, 2))], axis=0)
        # H is (replica, K, L, half=2, 128)
        W = np.mean(np.linalg.norm(H[..., 0, :] - H[..., 1, :], axis=-1), axis=(0, 1))
        # Fair same-P (50-frame) between-replica divergence: pool the 20 half
        # latents per replica and average all cross-replica pair distances.
        # H is (3,K,L,half=2,128); move half next to K then pool K*2 samples.
        Hs = H.transpose(0, 1, 3, 2, 4).reshape(3, H.shape[1] * H.shape[3], L, 128)  # 3,20,L,128
        B_half = np.zeros(L)
        for a, b in ((0, 1), (0, 2), (1, 2)):
            # (20,1,L,128) - (1,20,L,128) -> mean norm over 400 pairs
            diff = Hs[a][:, None, :, :] - Hs[b][None, :, :, :]
            B_half += np.linalg.norm(diff, axis=-1).mean(axis=(0, 1))
        B_half /= 3.0
        zmean_norm = np.linalg.norm(Z.mean(axis=0), axis=-1)
        tok = pd.read_csv(OUT / f"{prot}_rdet_full100.csv")
        df = pd.DataFrame({"protein": prot, "residue_index": np.arange(L), "resid": tok.resid, "resname": tok.resname,
                           "B_z_full": B, "B_z_half_matchedP": B_half, "W_z": W,
                           "BW_z_full_over_halfW": B / np.where(W > 0, W, np.nan),
                           "BW_z": B_half / np.where(W > 0, W, np.nan), "z_mean_norm": zmean_norm,
                           "L0_margin_mean": np.mean(margins, axis=0), "rdet_L0_strict": tok.rdet})
        a = df.loc[df.rdet_L0_strict, "BW_z"].dropna()
        b = df.loc[~df.rdet_L0_strict, "BW_z"].dropna()
        rec = {"n": int(len(df)), "median_BW_z_other": float(b.median()),
               "rdet_BW_z": df.loc[df.rdet_L0_strict, ["resid", "resname", "BW_z", "L0_margin_mean"]].to_dict("records"),
               "mannwhitney_one_sided_p_rdet_gt_other": float(mannwhitneyu(a, b, alternative="greater").pvalue),
               "spearman_BWz_vs_BWtok_margin": float(spearmanr(df.BW_z, df.L0_margin_mean).statistic),
               "top10_BWz": df.nlargest(10, "BW_z")[["resid", "resname", "BW_z", "L0_margin_mean"]].to_dict("records")}
        summary[prot] = rec
        rows.append(df)
        print(prot, json.dumps(rec, indent=2), flush=True)
    pd.concat(rows, ignore_index=True).to_csv(OUT / "pilot_continuous_latent_metrics.csv", index=False)
    (OUT / "pilot_continuous_latent_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
