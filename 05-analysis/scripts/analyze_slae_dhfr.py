#!/usr/bin/env python3
"""Analyze SLAE P100 embeddings for DHFR and relate to ENSEMBITS latent residual."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "05-analysis/results/slae_panel"
RES = ROOT / "05-analysis/results"
rows = []
for r in (1, 2, 3):
    z = np.load(DIR / f"3dau_A_R{r}__P100__autoencoder.npz")
    E = z["embeddings"].astype(np.float64)
    mu = E.mean(axis=0)
    norm = np.linalg.norm(E, axis=-1)
    mn = norm.mean(axis=0)
    Eh = E / norm[:, :, None]
    mh = mu / np.linalg.norm(mu, axis=-1)[:, None]
    cos = (Eh * mh[None, :, :]).sum(axis=-1)
    angular = 1 - cos.mean(axis=0)
    disp = np.sqrt(((E - mu) ** 2).mean(axis=(0, 2)))
    for i in range(E.shape[1]):
        rows.append({"replica": r, "residue_index": i, "resid": int(z["resids"][i]), "resname": str(z["resnames"][i]),
                     "slae_disp": float(disp[i]), "slae_mean_norm": float(mn[i]), "slae_relative_disp": float(disp[i] / mn[i]),
                     "slae_angular_disp": float(angular[i]), "slae_radial_cv": float(norm[:, i].std() / mn[i])})
per = pd.DataFrame(rows)
per.to_csv(DIR / "dhfr_slae_metrics_per_rep.csv", index=False)
avg = per.groupby("residue_index").agg(resid=("resid", "first"), resname=("resname", "first"), slae_disp=("slae_disp", "mean"),
                                      slae_mean_norm=("slae_mean_norm", "mean"), slae_relative_disp=("slae_relative_disp", "mean"),
                                      slae_angular_disp=("slae_angular_disp", "mean"), slae_radial_cv=("slae_radial_cv", "mean")).reset_index()
lat = pd.read_csv(RES / "panel_scan/3dau_A_latent_residual_table.csv")
m = lat.merge(avg, on=["residue_index", "resid", "resname"])
# SLAE angular residual beyond local conventional metrics.
X = np.column_stack([np.ones(len(m)), np.log(m.CA_RMSF_A), m.chi1_zero_filled, m.has_chi1, m.rsa_median]); y = np.log(m.slae_angular_disp + 1e-12)
b = np.linalg.lstsq(X, y, rcond=None)[0]; fit = X @ b; res = y - fit
m["slae_angular_resid_z"] = (res - res.mean()) / res.std(ddof=1); r2 = 1 - ((y - fit) ** 2).sum() / ((y - y.mean()) ** 2).sum()
m.to_csv(DIR / "dhfr_slae_ensembits_merged.csv", index=False)
rec = {"n": int(len(m)), "slae_angular_residual_model_R2": float(r2), "coefficients_logRMSF_chi1_haschi1_RSA": b[1:].tolist(), "spearman": {}}
for c in ["slae_disp", "slae_relative_disp", "slae_angular_disp", "slae_radial_cv", "slae_angular_resid_z"]:
    rec["spearman"][c] = {}
    for d in ["BW_z", "resid_z", "CA_RMSF_A", "chi1_zero_filled", "rsa_median"]:
        h = m[[c, d]].dropna(); rec["spearman"][c][d] = float(spearmanr(h[c], h[d]).statistic)
# reproducibility of SLAE angular dispersion across replicate trajectories
rhos = []
for a, b_ in ((1, 2), (1, 3), (2, 3)):
    pa = per[per.replica == a].set_index("residue_index").slae_angular_disp; pb = per[per.replica == b_].set_index("residue_index").slae_angular_disp
    rhos.append(float(spearmanr(pa, pb).statistic))
rec["slae_angular_disp_replica_pairwise_rho"] = rhos
rec["top_slae_angular_resid"] = m.nlargest(12, "slae_angular_resid_z")[["resid", "resname", "slae_angular_resid_z", "resid_z", "CA_RMSF_A", "rsa_median"]].to_dict("records")
rec["rdet_Glu80"] = m[m.resid == 80][["resid", "resname", "slae_angular_disp", "slae_angular_resid_z", "BW_z", "resid_z"]].to_dict("records")
(DIR / "dhfr_slae_analysis_summary.json").write_text(json.dumps(rec, indent=2), encoding="utf-8")
print(json.dumps(rec, indent=2))
