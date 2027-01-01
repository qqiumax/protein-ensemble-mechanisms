#!/usr/bin/env python3
"""Independent raw C-alpha neighbour-shell profile test.

For each residue/frame: sorted distances to its 15 nearest other C-alpha atoms
(Angstrom), i.e. the radial shape of the local neighbour shell with no learned
model and no orientation/dihedral information. Energy-distance B/W across
replicas and time halves, as for previous physical checks.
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


def energy_distance(X: np.ndarray, Y: np.ndarray) -> float:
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
            ca_idx = np.array([next(a.index for a in r.atoms if a.name == "CA") for r in traj.topology.residues])
            sel = np.where(t >= 1000.0 - 1e-6)[0][::20]
            ca = (traj[sel].xyz[:, ca_idx, :] * 10.0).astype(np.float32)  # F,L,3
            F, L, _ = ca.shape
            feat = np.empty((F, L, 15), dtype=np.float32)
            for f in range(F):
                D = cdist(ca[f], ca[f])
                np.fill_diagonal(D, np.inf)
                feat[f] = np.partition(D, 15, axis=1)[:, :15]
                feat[f].sort(axis=1)
            reps.append((feat, t[sel]))
            print(prot, "R", rep, "profile", feat.shape, "range", float(feat.min()), float(feat.max()), flush=True)
        tok = pd.read_csv(OUT / f"{prot}_rdet_full100.csv")
        L = tok.shape[0]
        B = np.full(L, np.nan)
        W = np.full(L, np.nan)
        for i in range(L):
            B[i] = np.mean([energy_distance(reps[a][0][:, i, :], reps[b][0][:, i, :]) for a, b in ((0, 1), (0, 2), (1, 2))])
            W[i] = np.mean([energy_distance(X[t <= 50000.0][:, i, :], X[t > 50000.0][:, i, :]) for X, t in reps])
            if (i + 1) % 30 == 0:
                print(prot, f"{i+1}/{L}", flush=True)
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
    pd.concat(rows, ignore_index=True).to_csv(OUT / "pilot_ca_neighbor_shell_energy.csv", index=False)
    (OUT / "pilot_ca_neighbor_shell_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
