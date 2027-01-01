#!/usr/bin/env python3
"""Independent raw-backbone phi/psi validation of pilot token-divergence candidates.

Uses all saved ATLAS frames from 1-100 ns (excluding t=0). For each residue:
  m_r = replica mean of [sin(phi), cos(phi), sin(psi), cos(psi)]
  B   = mean pairwise squared distance between replica means
  W   = mean squared distance between first-half and second-half means within replica
  BW  = B / W
No ENSEMBITS descriptor/token is used in these quantities.
"""
from __future__ import annotations

import json
from pathlib import Path

import mdtraj as md
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WS = ROOT.parent
RAW = WS / "microenv-precursor-transitions" / "04-data" / "raw" / "atlas" / "extracted"
OUT = HERE / "results"


def circular_stats(traj, kind: str, n_res: int):
    if kind == "phi":
        idx, ang = md.compute_phi(traj)
        res_atom_col = 1  # N of residue i
    else:
        idx, ang = md.compute_psi(traj)
        res_atom_col = 0  # N of residue i
    res = np.array([traj.topology.atom(int(row[res_atom_col])).residue.index for row in idx], dtype=int)
    out = np.full((ang.shape[0], n_res, 2), np.nan, dtype=np.float32)
    out[:, res, 0] = np.sin(ang)
    out[:, res, 1] = np.cos(ang)
    return out


def main() -> None:
    rows = []
    summary = {}
    for prot in ("2qev_A", "3mx7_A"):
        repdata = []
        times = None
        for rep in (1, 2, 3):
            traj = md.load_xtc(str(RAW / prot / f"{prot}_prod_R{rep}_fit.xtc"), top=str(RAW / prot / f"{prot}.pdb"))
            t = np.round(traj.time.astype(float), 6)
            sel = t >= 1000.0 - 1e-6
            sub = traj[sel]
            times = t[sel]
            cphi = circular_stats(sub, "phi", sub.n_residues)
            cpsi = circular_stats(sub, "psi", sub.n_residues)
            X = np.concatenate([cphi, cpsi], axis=2)  # frames,L,4
            repdata.append((X, times))
            print(prot, "R", rep, X.shape, flush=True)
        # Each replica: full mean, first/second-half means.
        means = np.stack([X.mean(axis=0) for X, _ in repdata])  # 3,L,4
        h1 = np.stack([X[t <= 50000.0].mean(axis=0) for X, t in repdata])
        h2 = np.stack([X[t > 50000.0].mean(axis=0) for X, t in repdata])
        L = means.shape[1]
        valid = np.isfinite(means).all(axis=(0, 2)) & np.isfinite(h1).all(axis=(0, 2)) & np.isfinite(h2).all(axis=(0, 2))
        B = np.full(L, np.nan)
        W = np.full(L, np.nan)
        for i in range(L):
            if not valid[i]:
                continue
            B[i] = np.mean([np.sum((means[a, i] - means[b, i]) ** 2) for a, b in ((0, 1), (0, 2), (1, 2))])
            W[i] = np.mean([np.sum((h1[r, i] - h2[r, i]) ** 2) for r in range(3)])
        tok = pd.read_csv(OUT / f"{prot}_rdet_full100.csv")
        cross = pd.read_json(OUT / "cross_level_convergence.json")
        conv = {r["resid"] for r in cross["proteins"][prot]["ge90"]["convergent_ge2_levels"]}
        df = pd.DataFrame({"protein": prot, "residue_index": np.arange(L), "resid": tok.resid, "resname": tok.resname,
                           "B_replica_phi_psi": B, "W_time_half_phi_psi": W, "BW_phi_psi": B / W.clip(min=1e-15),
                           "rdet_L0_strict": tok.rdet, "cross_level_ge90": tok.resid.isin(conv)})
        rows.append(df)
        a = df.loc[df.rdet_L0_strict, "BW_phi_psi"].dropna()
        b = df.loc[~df.rdet_L0_strict, "BW_phi_psi"].dropna()
        rec = {"n_valid": int(df.BW_phi_psi.notna().sum()), "median_BW_other": float(b.median()),
               "rdet_BW": df.loc[df.rdet_L0_strict & df.BW_phi_psi.notna(), ["resid", "resname", "BW_phi_psi"]].to_dict("records"),
               "cross_level_ge90_BW": df.loc[df.cross_level_ge90 & df.BW_phi_psi.notna(), ["resid", "resname", "BW_phi_psi"]].to_dict("records"),
               "mannwhitney_one_sided_p_rdet_gt_other": float(mannwhitneyu(a, b, alternative="greater").pvalue) if len(a) and len(b) else None,
               "spearman_BW_vs_descriptor_eta2": float(spearmanr(df.BW_phi_psi, tok.eta2_full100, nan_policy="omit").statistic)}
        summary[prot] = rec
        print(prot, json.dumps(rec, indent=2), flush=True)
    pd.concat(rows, ignore_index=True).to_csv(OUT / "pilot_phi_psi_replica_metrics.csv", index=False)
    (OUT / "pilot_phi_psi_validation_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
