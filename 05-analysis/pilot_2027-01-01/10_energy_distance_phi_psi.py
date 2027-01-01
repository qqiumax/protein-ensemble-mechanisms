#!/usr/bin/env python3
"""Distribution-level independent phi/psi check for pilot rDET candidates.

Uses energy distance on 4-D per-frame [sin phi, cos phi, sin psi, cos psi]
vectors, not just circular means. Every 20th saved frame is used (about 495
frames/replica) for tractability. B = mean pairwise energy distance between
replica full distributions; W = mean energy distance between first- and
second-half distributions within the same replica. BW=B/W.
"""
from __future__ import annotations

import json
from pathlib import Path

import mdtraj as md
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import mannwhitneyu

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WS = ROOT.parent
RAW = WS / "microenv-precursor-transitions" / "04-data" / "raw" / "atlas" / "extracted"
OUT = HERE / "results"


def angle_features(traj, kind: str, n_res: int):
    if kind == "phi":
        idx, ang = md.compute_phi(traj)
        col = 1
    else:
        idx, ang = md.compute_psi(traj)
        col = 0
    res = np.array([traj.topology.atom(int(row[col])).residue.index for row in idx], dtype=int)
    out = np.full((ang.shape[0], n_res, 2), np.nan, dtype=np.float32)
    out[:, res, 0] = np.sin(ang)
    out[:, res, 1] = np.cos(ang)
    return out


def energy_distance(X: np.ndarray, Y: np.ndarray) -> float:
    """Unbiased multivariate energy distance (Euclidean)."""
    n, m = len(X), len(Y)
    dxy = cdist(X, Y).mean()
    dxx = cdist(X, X).sum() / (n * (n - 1))
    dyy = cdist(Y, Y).sum() / (m * (m - 1))
    return float(2 * dxy - dxx - dyy)


def main() -> None:
    rows = []
    summary = {}
    for prot in ("2qev_A", "3mx7_A"):
        reps = []
        for rep in (1, 2, 3):
            traj = md.load_xtc(str(RAW / prot / f"{prot}_prod_R{rep}_fit.xtc"), top=str(RAW / prot / f"{prot}.pdb"))
            t = np.round(traj.time.astype(float), 6)
            sel = np.where(t >= 1000.0 - 1e-6)[0]
            sel = sel[::20]  # deterministic thinning, ~495 frames
            sub = traj[sel]
            X = np.concatenate([angle_features(sub, "phi", sub.n_residues), angle_features(sub, "psi", sub.n_residues)], axis=2)
            reps.append((X, t[sel]))
            print(prot, "R", rep, "samples", X.shape, flush=True)
        tok = pd.read_csv(OUT / f"{prot}_rdet_full100.csv")
        L = tok.shape[0]
        B = np.full(L, np.nan)
        W = np.full(L, np.nan)
        for i in range(L):
            if not all(np.isfinite(X[:, i, :]).all() for X, _ in reps):
                continue
            B[i] = np.mean([energy_distance(reps[a][0][:, i, :], reps[b][0][:, i, :]) for a, b in ((0, 1), (0, 2), (1, 2))])
            W[i] = np.mean([energy_distance(X[t <= 50000.0][:, i, :], X[t > 50000.0][:, i, :]) for X, t in reps])
        df = pd.DataFrame({"protein": prot, "residue_index": np.arange(L), "resid": tok.resid, "resname": tok.resname,
                           "B_energy_replica": B, "W_energy_timehalf": W, "BW_energy": B / np.where(W > 0, W, np.nan),
                           "rdet_L0_strict": tok.rdet})
        rows.append(df)
        a = df.loc[df.rdet_L0_strict, "BW_energy"].dropna()
        b = df.loc[~df.rdet_L0_strict, "BW_energy"].dropna()
        rec = {"n_valid": int(df.BW_energy.notna().sum()), "median_BW_other": float(b.median()),
               "rdet_BW_energy": df.loc[df.rdet_L0_strict & df.BW_energy.notna(), ["resid", "resname", "BW_energy"]].to_dict("records"),
               "mannwhitney_one_sided_p_rdet_gt_other": float(mannwhitneyu(a, b, alternative="greater").pvalue),
               "top5_BW_energy_resids": df.nlargest(5, "BW_energy")[["resid", "resname", "BW_energy"]].to_dict("records")}
        summary[prot] = rec
        print(prot, json.dumps(rec, indent=2), flush=True)
    pd.concat(rows, ignore_index=True).to_csv(OUT / "pilot_phi_psi_energy_distance.csv", index=False)
    (OUT / "pilot_phi_psi_energy_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
