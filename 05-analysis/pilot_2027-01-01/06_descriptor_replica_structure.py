#!/usr/bin/env python3
"""Do replica-divergent tokens mark real local backbone-descriptor differences?

For every residue, compute the ENSEMBITS 256-D standardized local backbone
descriptor on all 90 frames of each replica. Multivariate eta^2 is the fraction
of descriptor variance across the 270 frames explained by replica identity.
This checks whether a full-token difference corresponds to separated local
geometry distributions, rather than only a codebook boundary.
"""
from __future__ import annotations

import sys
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

BB = ROOT / "04-data" / "derived" / "pilot_backbone"
OUT = HERE / "results"
DESC = HERE / "descriptors"
DESC.mkdir(exist_ok=True)


def main() -> None:
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    ens = load_model(REPO / "ckpt" / "bioemu_cath_misato_lam10", device=device)
    summary = {"note": "Exploratory physical correlate of ENSEMBITS replica-divergent L0 tokens.", "proteins": {}}
    for prot in ("2qev_A", "3mx7_A"):
        desc = []
        for rep in (1, 2, 3):
            cache = DESC / f"{prot}_R{rep}_std_desc.npy"
            if cache.exists():
                d = np.load(cache)
            else:
                coords = np.load(BB / f"{prot}_R{rep}_baseline90_bb.npy")
                with torch.no_grad():
                    x = _descriptor(torch.from_numpy(coords), device, convention=ens.dihedral_convention,
                                    chain_break_cutoff=ens.chain_break_cutoff).to(device)
                    mu = torch.as_tensor(ens.mean, dtype=x.dtype, device=device)
                    sd = torch.as_tensor(ens.std, dtype=x.dtype, device=device)
                    d = ((x - mu) / sd).cpu().numpy().astype(np.float32)  # P,L,256
                np.save(cache, d)
            desc.append(d)
        D = np.stack(desc)  # 3,P,L,256
        L = D.shape[2]
        # Eta^2 across all 270 frames for each residue.
        grand = D.mean(axis=(0, 1))  # L,256
        means = D.mean(axis=1)  # 3,L,256
        tss = ((D - grand[None, None]) ** 2).sum(axis=(0, 1, 3))  # L
        bss = len(D[0]) * ((means - grand[None]) ** 2).sum(axis=(0, 2))  # L
        eta2 = bss / tss
        # Mean pairwise separation of replica centroids, relative to pooled within scatter.
        wss = ((D - means[:, None]) ** 2).sum(axis=(0, 1, 3)) / (len(D) * (len(D[0]) - 1))
        sep = np.zeros(L)
        for i, j in ((0, 1), (0, 2), (1, 2)):
            sep += ((means[i] - means[j]) ** 2).sum(axis=-1)
        sep /= 3.0
        ratio = sep / wss.clip(min=1e-12)
        rob = pd.read_csv(OUT / "pilot_token_robustness.csv")
        rob = rob[rob.protein == prot].reset_index(drop=True)
        df = pd.DataFrame({"protein": prot, "residue_index": np.arange(L), "resid": rob.resid, "resname": rob.resname,
                           "eta2_replica": eta2, "between_centroid_sq_over_within_var": ratio,
                           "L0_rdet_all10": rob["L0_rdet_ge100"]})
        df.to_csv(OUT / f"{prot}_descriptor_replica_eta.csv", index=False)
        a = df.loc[df.L0_rdet_all10, "eta2_replica"]
        b = df.loc[~df.L0_rdet_all10, "eta2_replica"]
        p = mannwhitneyu(a, b, alternative="greater").pvalue
        summary["proteins"][prot] = {
            "n_rdet_all10": int(len(a)), "n_other": int(len(b)),
            "median_eta2_rdet": float(a.median()), "median_eta2_other": float(b.median()),
            "mannwhitney_one_sided_p": float(p),
            "spearman_eta2_vs_is_rdet": float(spearmanr(df.eta2_replica, df.L0_rdet_all10.astype(int)).statistic),
            "top_eta2_resids": [int(x) for x in df.nlargest(12, "eta2_replica").resid],
            "rdet_eta2_per_resid": {int(r.resid): float(r.eta2_replica) for _, r in df[df.L0_rdet_all10].iterrows()},
        }
        print(prot, summary["proteins"][prot], flush=True)
    (OUT / "descriptor_replica_summary.json").write_text(__import__("json").dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
