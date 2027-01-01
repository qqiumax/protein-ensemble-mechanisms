#!/usr/bin/env python3
"""Window-sensitivity check: continuous ENSEMBITS latent divergence BW_z on the
early 1.0-9.9 ns 90-frame pilot ensembles (10 random 45/45 splits).
Compared with the full-100ns P100 definition in results/pilot_continuous_latent_metrics.csv.
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, torch
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WS = ROOT.parent
REPO = WS / "microenv-precursor-transitions" / "tools" / "Ensembits_release"
sys.path.insert(0, str(REPO))
from ensembits.descriptor import _descriptor
from ensembits.featurize import load_model

BB = ROOT / "04-data" / "derived" / "pilot_backbone"
OUT = HERE / "results"


def latents(model, desc):
    return model.encoder(desc).float().cpu().numpy()


def main():
    device = "cuda:0"
    ens = load_model(REPO / "ckpt" / "bioemu_cath_misato_lam10", device=device)
    model = ens.model
    model.eval()
    rows, summary = [], {}
    full100 = pd.read_csv(OUT / "pilot_continuous_latent_metrics.csv")
    for prot in ("2qev_A", "3mx7_A"):
        Zs, Hs_all = [], []
        for rep in (1, 2, 3):
            coords = np.load(BB / f"{prot}_R{rep}_baseline90_bb.npy")
            with torch.no_grad():
                desc = _descriptor(torch.from_numpy(coords), device, convention=ens.dihedral_convention, chain_break_cutoff=ens.chain_break_cutoff).to(device)
                desc = ((desc - torch.as_tensor(ens.mean, dtype=desc.dtype, device=device)) / torch.as_tensor(ens.std, dtype=desc.dtype, device=device)).transpose(0, 1).contiguous()
                zf = latents(model, desc)
                rng = np.random.default_rng(20270400 + 100 * rep + (0 if prot.startswith("2") else 10))
                zh = []
                for s in range(10):
                    perm = rng.permutation(90)
                    zh.append(np.stack([latents(model, desc[:, perm[:45], :].contiguous()), latents(model, desc[:, perm[45:], :].contiguous())], axis=1))
                Hs_all.append(np.stack(zh, axis=0))  # K,L,2,128
                Zs.append(zf)
            print(prot, "R", rep, "early90 done", flush=True)
        H = np.stack(Hs_all)  # 3,K,L,2,128
        L = H.shape[2]
        W = np.mean(np.linalg.norm(H[..., 0, :] - H[..., 1, :], axis=-1), axis=(0, 1))
        Hs = H.transpose(0, 1, 3, 2, 4).reshape(3, 20, L, 128)
        B = np.zeros(L)
        for a, b in ((0, 1), (0, 2), (1, 2)):
            diff = Hs[a][:, None, :, :] - Hs[b][None, :, :, :]
            B += np.linalg.norm(diff, axis=-1).mean(axis=(0, 1))
        B /= 3.0
        df = pd.DataFrame({"protein": prot, "residue_index": np.arange(L), "B_z_half": B, "W_z": W, "BW_z_early90": B / np.where(W > 0, W, np.nan)})
        f = full100[full100.protein == prot][["residue_index", "resid", "resname", "BW_z", "rdet_L0_strict"]].rename(columns={"BW_z": "BW_z_full100"})
        df = df.merge(f, on="residue_index")
        rho = spearmanr(df.BW_z_early90, df.BW_z_full100).statistic
        qe, qf = df.BW_z_early90.quantile(.9), df.BW_z_full100.quantile(.9)
        overlap = int(((df.BW_z_early90 >= qe) & (df.BW_z_full100 >= qf)).sum())
        early_strict = set(df.loc[df.BW_z_early90 >= qe, "resid"].astype(int))
        rdet_early_top = [int(x) for x in df.loc[df.rdet_L0_strict, "resid"] if int(x) in early_strict]
        summary[prot] = {"spearman_early90_vs_full100": float(rho), "top10pct_n": int((df.BW_z_early90 >= qe).sum()), "top10pct_overlap": overlap,
                         "rdet_full100_in_early_top10pct": rdet_early_top}
        rows.append(df)
        print(prot, summary[prot], flush=True)
    pd.concat(rows, ignore_index=True).to_csv(OUT / "pilot_continuous_latent_early90.csv", index=False)
    (OUT / "pilot_continuous_latent_early90_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
