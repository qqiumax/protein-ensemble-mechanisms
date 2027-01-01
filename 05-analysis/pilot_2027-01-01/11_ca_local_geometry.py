#!/usr/bin/env python3
"""Independent local C-alpha geometry check for pilot token-divergence candidates.

For each residue i, feature vector = C-alpha distances to sequence neighbours
i±1,...,i±4 (up to 8 values, Angstrom). This uses raw C-alpha coordinates only
and captures local backbone geometry more directly than global phi/psi means.
Energy-distance B (between replicas) / W (between time halves) as before.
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
OFFSETS = [-4, -3, -2, -1, 1, 2, 3, 4]


def energy_distance(X: np.ndarray, Y: np.ndarray) -> float:
    n, m = len(X), len(Y)
    dxy = cdist(X, Y).mean()
    dxx = cdist(X, X).sum() / (n * (n - 1))
    dyy = cdist(Y, Y).sum() / (m * (m - 1))
    return float(2 * dxy - dxx - dyy)


def features(ca: np.ndarray) -> np.ndarray:
    """ca (n_frames,L,3) -> (n_frames,L,8) with NaN for out-of-range neighbours."""
    F, L, _ = ca.shape
    out = np.full((F, L, len(OFFSETS)), np.nan, dtype=np.float32)
    for j, off in enumerate(OFFSETS):
        for i in range(L):
            k = i + off
            if 0 <= k < L:
                out[:, i, j] = np.linalg.norm(ca[:, i, :] - ca[:, k, :], axis=1)
    return out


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
            ca = (traj[sel].xyz[:, ca_idx, :] * 10.0).astype(np.float32)
            reps.append((features(ca), t[sel]))
            print(prot, "R", rep, "samples", len(sel), flush=True)
        tok = pd.read_csv(OUT / f"{prot}_rdet_full100.csv")
        L = tok.shape[0]
        B = np.full(L, np.nan)
        W = np.full(L, np.nan)
        for i in range(L):
            valid = [np.isfinite(X[:, i, :]).all(axis=1) for X, _ in reps]
            if not all(v.sum() > 10 for v in valid):
                continue
            Bi = []
            for a, b in ((0, 1), (0, 2), (1, 2)):
                Xa, Xb = reps[a][0][valid[a]][:, i, :], reps[b][0][valid[b]][:, i, :]
                # Sequence-neighbour availability is the same across replicas.
                Bi.append(energy_distance(Xa, Xb))
            B[i] = np.mean(Bi)
            Wi = []
            for (X, t), v in zip(reps, valid):
                Xv = X[v][:, i, :]
                tv = t[v]
                Wi.append(energy_distance(Xv[tv <= 50000.0], Xv[tv > 50000.0]))
            W[i] = np.mean(Wi)
        df = pd.DataFrame({"protein": prot, "residue_index": np.arange(L), "resid": tok.resid, "resname": tok.resname,
                           "B_energy_replica": B, "W_energy_timehalf": W, "BW_energy": B / np.where(W > 0, W, np.nan),
                           "rdet_L0_strict": tok.rdet})
        rows.append(df)
        a = df.loc[df.rdet_L0_strict, "BW_energy"].dropna()
        b = df.loc[~df.rdet_L0_strict, "BW_energy"].dropna()
        rec = {"n_valid": int(df.BW_energy.notna().sum()), "n_rdet_valid": int(len(a)), "median_BW_other": float(b.median()),
               "rdet_BW_energy": df.loc[df.rdet_L0_strict & df.BW_energy.notna(), ["resid", "resname", "BW_energy"]].to_dict("records"),
               "mannwhitney_one_sided_p_rdet_gt_other": float(mannwhitneyu(a, b, alternative="greater").pvalue) if len(a) else None,
               "top5_BW_energy_resids": df.nlargest(5, "BW_energy")[["resid", "resname", "BW_energy"]].to_dict("records")}
        summary[prot] = rec
        print(prot, json.dumps(rec, indent=2), flush=True)
    pd.concat(rows, ignore_index=True).to_csv(OUT / "pilot_ca_local_geometry_energy.csv", index=False)
    (OUT / "pilot_ca_local_geometry_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
