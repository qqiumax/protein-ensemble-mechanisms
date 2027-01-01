#!/usr/bin/env python3
"""Summarize repeated-split ENSEMBITS token reliability and robust rdet flags."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
TOK = HERE / "tokens"
RESPLIT = HERE / "tokens_resplit"
SLAE_DIR = HERE.parents[1].parent / "microenv-precursor-transitions" / "05-analysis" / "results" / "embeddings"


def main() -> None:
    summary = {"note": "10 seeded random balanced 45/45 frame splits per replica; exploratory pilot.", "proteins": {}}
    frames = []
    for prot in ("2qev_A", "3mx7_A"):
        meta = np.load(SLAE_DIR / f"{prot}_R1__baseline__base.npz")
        df = pd.DataFrame({"protein": prot, "residue_index": np.arange(len(meta["resids"])),
                           "resid": meta["resids"], "resname": meta["resnames"]})
        rec = {}
        for lev in (0, 1, 2):
            for r in (1, 2, 3):
                z = np.load(RESPLIT / f"{prot}_R{r}_resplit.npz")
                agree = (z["tokens"][:, 0, :, lev] == z["tokens"][:, 1, :, lev]).mean(axis=0)
                df[f"R{r}_L{lev}_split_stability"] = agree
                df[f"R{r}_L{lev}_full"] = np.load(TOK / f"{prot}_R{r}_ensembits.npz")["tokens_rvq"][:, lev]
            stab = [f"R{r}_L{lev}_split_stability" for r in (1, 2, 3)]
            full = [f"R{r}_L{lev}_full" for r in (1, 2, 3)]
            df[f"L{lev}_min_split_stability"] = df[stab].min(axis=1)
            df[f"L{lev}_mean_split_stability"] = df[stab].mean(axis=1)
            df[f"L{lev}_full_divergent"] = df[full].nunique(axis=1) > 1
            for th in (0.8, 0.9, 1.0):
                df[f"L{lev}_rdet_ge{int(th * 100)}"] = (df[f"L{lev}_min_split_stability"] >= th) & df[f"L{lev}_full_divergent"]
            rec[f"L{lev}"] = {
                "mean_split_agreement_per_replica": [float(df[f"R{r}_L{lev}_split_stability"].mean()) for r in (1, 2, 3)],
                "overall_mean_split_agreement": float(df[f"L{lev}_mean_split_stability"].mean()),
                "n_full_divergent": int(df[f"L{lev}_full_divergent"].sum()),
                "n_rdet_min_stability_ge80pct": int(df[f"L{lev}_rdet_ge80"].sum()),
                "n_rdet_min_stability_ge90pct": int(df[f"L{lev}_rdet_ge90"].sum()),
                "n_rdet_all_10_splits_stable": int(df[f"L{lev}_rdet_ge100"].sum()),
                "rdet_all10_resids": [int(x) for x in df.loc[df[f"L{lev}_rdet_ge100"], "resid"]],
                "rdet_ge90_resids": [int(x) for x in df.loc[df[f"L{lev}_rdet_ge90"], "resid"]],
            }
        summary["proteins"][prot] = rec
        frames.append(df)
    final = pd.concat(frames, ignore_index=True)
    final.to_csv(OUT / "pilot_token_robustness.csv", index=False)
    (OUT / "token_resplit_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    for prot, rec in summary["proteins"].items():
        print(prot)
        for lev, v in rec.items():
            print(" ", lev, {k: (round(x, 3) if isinstance(x, float) else x) for k, x in v.items() if "resids" not in k})
            print("     all10:", v["rdet_all10_resids"])
            print("     >=90%:", v["rdet_ge90_resids"])


if __name__ == "__main__":
    main()
