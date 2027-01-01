#!/usr/bin/env python3
"""CPU-only test: raw full-trajectory phi/psi circular variance vs ENSEMBITS latent residual."""
from __future__ import annotations
from pathlib import Path
import json
import mdtraj as md
import numpy as np, pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "05-analysis/results"
OUT = RES / "cpu_dihedral_audit"
OUT.mkdir(exist_ok=True)


def one(chain):
    raw = ROOT / "04-data/raw/atlas/extracted" / chain
    lat = pd.read_csv(RES / "panel_scan" / f"{chain}_latent_residual_table.csv")
    L = len(lat)
    per = []
    for r in (1, 2, 3):
        traj = md.load_xtc(str(raw / f"{chain}_prod_R{r}_fit.xtc"), top=str(raw / f"{chain}.pdb"))
        assert traj.n_frames == 10001 and traj.n_residues == L
        iphi, phi = md.compute_phi(traj); ipsi, psi = md.compute_psi(traj)
        pcv = np.full(L, np.nan); qcv = np.full(L, np.nan)
        for row, ang in zip(iphi, phi):
            ri = traj.topology.atom(int(row[1])).residue.index
            pcv[ri] = 1 - np.abs(np.exp(1j * ang).mean())
        for row, ang in zip(ipsi, psi):
            ri = traj.topology.atom(int(row[0])).residue.index
            qcv[ri] = 1 - np.abs(np.exp(1j * ang).mean())
        per.append(pd.DataFrame({"residue_index": np.arange(L), f"phi_R{r}": pcv, f"psi_R{r}": qcv}))
    df = per[0]
    for x in per[1:]: df = df.merge(x, on="residue_index")
    df["phi_cv_mean"] = df[[f"phi_R{r}" for r in (1, 2, 3)]].mean(axis=1)
    df["psi_cv_mean"] = df[[f"psi_R{r}" for r in (1, 2, 3)]].mean(axis=1)
    df["raw_phi_psi_cv_sum"] = df.phi_cv_mean + df.psi_cv_mean
    m = lat.merge(df[["residue_index", "phi_cv_mean", "psi_cv_mean", "raw_phi_psi_cv_sum"]], on="residue_index")
    m["raw_dihedral_percentile"] = m.raw_phi_psi_cv_sum.rank(pct=True) * 100
    rec = {"chain": chain, "n": int(len(m)), "spearman": {}}
    for x in ["phi_cv_mean", "psi_cv_mean", "raw_phi_psi_cv_sum"]:
        rec["spearman"][x] = {}
        for y in ["BW_z", "resid_z", "CA_RMSF_A", "rsa_median", "chi1_zero_filled"]:
            h = m[[x, y]].dropna(); rec["spearman"][x][y] = {"rho": float(spearmanr(h[x], h[y]).statistic), "n": int(len(h))}
    rec["top10_raw_dihedral_percentile_of_latent_top12"] = m.nlargest(12, "resid_z")[["resid", "resname", "resid_z", "BW_z", "raw_phi_psi_cv_sum", "raw_dihedral_percentile"]].round(4).to_dict("records")
    # Only residues with complete raw phi/psi; rank among them for percentile already ties handled by pandas.
    return rec, m


def main():
    allrec = []
    for chain in ["3dau_A", "7rsa_A", "2pu9_A"]:
        rec, m = one(chain); allrec.append(rec)
        m.to_csv(OUT / f"{chain}_raw_dihedral_vs_latent.csv", index=False)
        print(chain, "rho raw_phi_psi_cv_sum vs resid_z", round(rec["spearman"]["raw_phi_psi_cv_sum"]["resid_z"]["rho"], 3), "vs BW_z", round(rec["spearman"]["raw_phi_psi_cv_sum"]["BW_z"]["rho"], 3))
        for x in rec["top10_raw_dihedral_percentile_of_latent_top12"][:8]:
            print(" ", x)
    (OUT / "summary_all.json").write_text(json.dumps(allrec, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
