#!/usr/bin/env python3
"""Decompose SLAE ensemble variation into radius, relative and angular components.

absolute dispersion = RMS distance of z_t from residue mean embedding.
relative dispersion = absolute dispersion / mean embedding norm.
angular dispersion  = 1 - mean cosine(z_t, mean z).
radial CV           = SD(norm z_t) / mean norm.

Also records simple cross-replica reproducibility of each readout. Exploratory.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WS = ROOT.parent
SLAE_DIR = WS / "microenv-precursor-transitions" / "05-analysis" / "results" / "embeddings"
OUT = HERE / "results"


def main() -> None:
    d = pd.read_csv(OUT / "pilot_residue_sensors.csv")
    rows = []
    for (prot, rep) in d[["protein", "replica"]].drop_duplicates().itertuples(index=False):
        E = np.load(SLAE_DIR / f"{prot}_R{rep}__baseline__base.npz")["embeddings"].astype(np.float64)
        mu = E.mean(axis=0)
        norm = np.linalg.norm(E, axis=-1)
        mn = norm.mean(axis=0)
        Eh = E / norm[:, :, None]
        mh = mu / np.linalg.norm(mu, axis=-1)[:, None]
        cos = (Eh * mh[None, :, :]).sum(axis=-1)
        angular = 1 - cos.mean(axis=0)
        radial_cv = norm.std(axis=0) / mn
        for r in range(E.shape[1]):
            rows.append({"protein": prot, "replica": rep, "residue_index": r,
                         "rel_disp": float(d.loc[(d.protein == prot) & (d.replica == rep) & (d.residue_index == r), "slae_disp"].iloc[0] / mn[r]),
                         "angular_disp": float(angular[r]), "radial_cv": float(radial_cv[r])})
    ext = d.merge(pd.DataFrame(rows), on=["protein", "replica", "residue_index"], how="left")
    ext.to_csv(OUT / "pilot_residue_sensors_extended.csv", index=False)
    summary = {}
    orig = {"absolute_dispersion": "slae_disp", "relative_dispersion": "rel_disp", "angular_dispersion": "angular_disp", "radial_cv": "radial_cv"}
    for prot, g in ext.groupby("protein"):
        avg = g.groupby("residue_index").agg({"ca_rmsf_A": "mean", "chi1_circvar": "mean", "rsa_median": "mean", "slae_mean_norm": "mean",
                                               "slae_disp": "mean", "rel_disp": "mean", "angular_disp": "mean", "radial_cv": "mean"})
        rec = {}
        for name, col in orig.items():
            corr = {}
            for other in ("ca_rmsf_A", "chi1_circvar", "rsa_median", "slae_mean_norm"):
                h = avg[[col, other]].dropna()
                corr[other] = float(spearmanr(h[col], h[other]).statistic)
            rhos = []
            for i, j in ((1, 2), (1, 3), (2, 3)):
                a = g[g.replica == i].set_index("residue_index")[col]
                b = g[g.replica == j].set_index("residue_index")[col]
                h = pd.concat([a, b], axis=1).dropna()
                rhos.append(float(spearmanr(h.iloc[:, 0], h.iloc[:, 1]).statistic))
            rec[name] = {"spearman_across_residue_means": corr, "replica_pairwise_rho": rhos, "mean_replica_rho": float(np.mean(rhos))}
        # Residual angular plasticity after conventional local-flexibility covariates.
        # Exploratory OLS per replica on log scale; n=residues, not independent biology.
        resid_rows = []
        for rep, h in g.groupby("replica"):
            m = h.dropna(subset=["angular_disp", "ca_rmsf_A", "chi1_circvar", "rsa_median"]).copy()
            X = np.column_stack([np.ones(len(m)), np.log(m.ca_rmsf_A), m.chi1_circvar, m.rsa_median])
            y = np.log(m.angular_disp + 1e-12)
            beta = np.linalg.lstsq(X, y, rcond=None)[0]
            fitted = X @ beta
            m["resid_ln_angular"] = y - fitted
            m["ols_r2"] = 1 - ((y - fitted) ** 2).sum() / ((y - y.mean()) ** 2).sum()
            resid_rows.append(m[["residue_index", "replica", "resid", "resname", "resid_ln_angular", "ols_r2"]])
        rr = pd.concat(resid_rows, ignore_index=True)
        piv = rr.pivot(index="residue_index", columns="replica", values="resid_ln_angular")
        rhos = []
        for i, j in ((1, 2), (1, 3), (2, 3)):
            hh = piv[[i, j]].dropna()
            rhos.append(float(spearmanr(hh[i], hh[j]).statistic))
        tmp = rr.groupby("residue_index").agg(resid=("resid", "first"), resname=("resname", "first"), mean=("resid_ln_angular", "mean"), min=("resid_ln_angular", "min")).sort_values("min", ascending=False)
        rec["angular_residual_on_log_rmsf_chi1_rsa"] = {
            "ols_r2_per_replica": [float(x) for x in rr.groupby("replica").ols_r2.first()],
            "residual_pairwise_rho": rhos,
            "top_by_min_across_replicas": [
                {"resid": int(r.resid), "resname": r.resname, "mean_residual": float(r["mean"]), "min_residual": float(r["min"])}
                for _, r in tmp.head(12).iterrows()
            ],
        }
        rr.to_csv(OUT / f"{prot}_slae_angular_residuals.csv", index=False)
        summary[prot] = rec
    (OUT / "slae_sensor_components_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
