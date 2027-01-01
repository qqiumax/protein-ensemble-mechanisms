#!/usr/bin/env python3
"""Residualize sliding-window BW_z within each window on local RMSF+chi1+RSA,
and summarize z-scored residual trajectories for structural regions of interest.
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain", required=True)
    ap.add_argument("--window-csv", required=True)
    ap.add_argument("--cov-csv", required=True)
    ap.add_argument("--out-prefix", required=True)
    args = ap.parse_args()
    df = pd.read_csv(args.window_csv)
    cov = pd.read_csv(args.cov_csv)
    out = []
    for w, g in df.groupby("window"):
        g = g.merge(cov[["residue_index", "chi1_zero_filled", "has_chi1", "rsa_median"]], on="residue_index", how="left")
        X = np.column_stack([np.ones(len(g)), np.log(g.CA_RMSF_A), g[["chi1_zero_filled", "has_chi1", "rsa_median"]].to_numpy(float)])
        y = np.log(g.BW_z)
        b = np.linalg.lstsq(X, y, rcond=None)[0]
        fit = X @ b
        resid = y - fit
        g["window_resid_z"] = (resid - resid.mean()) / resid.std(ddof=1)
        g["bwz_z"] = (g.BW_z - g.BW_z.mean()) / g.BW_z.std(ddof=1)
        g["window_r2"] = 1 - ((y - fit) ** 2).sum() / ((y - y.mean()) ** 2).sum()
        out.append(g)
    res = pd.concat(out, ignore_index=True)
    res.to_csv(args.out_prefix + "_residual.csv", index=False)
    regions = {"Met20_canonical_9_24": (9, 24), "Met20_Cterm_22_26": (22, 26), "FG_canonical_116_132": (116, 132), "FG_core_119_123": (119, 123), "Cterm_142_150": (142, 150)}
    rows = []
    for w, g in res.groupby("window"):
        rec = {"window": int(w), "start_ns": int(g.start_ns.iloc[0]), "end_ns": int(g.end_ns.iloc[0]), "median_BW_z": float(g.BW_z.median()), "window_R2": float(g.window_r2.iloc[0])}
        for name, (a, b) in regions.items():
            h = g[(g.resid >= a) & (g.resid <= b)]
            rec[name + "_mean_resid_z"] = float(h.window_resid_z.mean())
        rows.append(rec)
    summ = pd.DataFrame(rows)
    summ.to_csv(args.out_prefix + "_region_trajectory.csv", index=False)
    print(summ.to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
