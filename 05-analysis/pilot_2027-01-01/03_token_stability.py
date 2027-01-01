#!/usr/bin/env python3
"""Quantify ENSEMBITS token stability across split halves and independent replicas.

For each residue and RVQ level:
  within  = same token in odd-45 and even-45 frame halves of one replica;
  between = same full-90 token in two independent replicas.

A residue is flagged ``rdet`` (replica-divergent ensemble token) when every
replica is internally stable by the odd/even criterion yet the three full
replicas do not all yield the same token. This is a candidate exploratory
signal, not evidence of a mechanism.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TOK = HERE / "tokens"
SPL = HERE / "tokens_splits"
OUT = HERE / "results"
SLAE_DIR = ROOT.parent / "microenv-precursor-transitions" / "05-analysis" / "results" / "embeddings"


def main() -> None:
    summary = {"note": "Exploratory two-protein pilot; no mechanism test.", "proteins": {}}
    rows = []
    for prot in ("2qev_A", "3mx7_A"):
        meta = np.load(SLAE_DIR / f"{prot}_R1__baseline__base.npz")
        df = pd.DataFrame({"protein": prot, "residue_index": np.arange(len(meta["resids"])),
                           "resid": meta["resids"], "resname": meta["resnames"]})
        rec = {}
        for lev in (0, 1, 2):
            within = []
            for r in (1, 2, 3):
                full = np.load(TOK / f"{prot}_R{r}_ensembits.npz")
                a = np.load(SPL / f"{prot}_R{r}_odd.npz")["tokens_rvq"][:, lev]
                b = np.load(SPL / f"{prot}_R{r}_even.npz")["tokens_rvq"][:, lev]
                df[f"R{r}_L{lev}"] = full["tokens_rvq"][:, lev]
                df[f"R{r}_L{lev}_odd_eq_even"] = a == b
                within.append(float((a == b).mean()))
            fullcols = [f"R{r}_L{lev}" for r in (1, 2, 3)]
            stablecols = [f"R{r}_L{lev}_odd_eq_even" for r in (1, 2, 3)]
            between = [float((df[fullcols[i]] == df[fullcols[j]]).mean()) for i, j in ((0, 1), (0, 2), (1, 2))]
            internally_stable = df[stablecols].all(axis=1)
            divergent = df[fullcols].nunique(axis=1) > 1
            df[f"L{lev}_rdet"] = internally_stable & divergent
            df[f"L{lev}_between_replica_same"] = df[fullcols].nunique(axis=1) == 1
            rec[f"L{lev}"] = {
                "within_replica_odd_even_agreement": within,
                "mean_within_replica_agreement": float(np.mean(within)),
                "between_replica_full_agreement": between,
                "mean_between_replica_agreement": float(np.mean(between)),
                "gap_within_minus_between": float(np.mean(within) - np.mean(between)),
                "n_all_three_full_same": int(df[f"L{lev}_between_replica_same"].sum()),
                "n_internally_stable_all3": int(internally_stable.sum()),
                "n_rdet_internally_stable_but_divergent": int(df[f"L{lev}_rdet"].sum()),
            }
        summary["proteins"][prot] = rec
        rows.append(df)
    out = pd.concat(rows, ignore_index=True)
    sensors = pd.read_csv(OUT / "pilot_residue_sensors.csv")
    avg = sensors.groupby(["protein", "residue_index"]).agg(
        ca_rmsf_A_mean=("ca_rmsf_A", "mean"), chi1_circvar_mean=("chi1_circvar", "mean"),
        rsa_median=("rsa_median", "mean"), slae_disp_mean=("slae_disp", "mean"),
        slae_mean_norm=("slae_mean_norm", "mean"),
    ).reset_index()
    out = out.merge(avg, on=["protein", "residue_index"], how="left")
    out.to_csv(OUT / "pilot_token_stability.csv", index=False)
    for lev in (0, 1, 2):
        for prot, g in out.groupby("protein"):
            d = g[g[f"L{lev}_rdet"]]
            summary["proteins"][prot][f"L{lev}"]["rdet_resids"] = [int(x) for x in d.resid]
    (OUT / "token_stability_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
