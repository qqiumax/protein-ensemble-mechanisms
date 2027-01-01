#!/usr/bin/env python3
"""Deeper nuance analysis: decompose BW_z into protein-global, conventional local
flexibility/chemistry, and residual components on the four-protein pilot sample.

Models on log(BW_z):
  M0: protein fixed intercepts only (global dynamic scale).
  M1: M0 + log(local C-alpha RMSF).
  M2: M1 + chi1 circular variance (zero-filled for Gly/Ala) + has-chi1 + RSA.
Residuals from M2 are standardized within protein; strict L0 rDET residues are
compared with other residues (one-sided, exploratory).
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "05-analysis" / "results"
OUT = RES / "residual_bwz_multivariate"
OUT.mkdir(parents=True, exist_ok=True)
COV = RES / "conventional_covariates"


def load():
    rows = []
    for prot in ("2qev_A", "3mx7_A", "1utg_A", "4xo1_A"):
        if prot in ("2qev_A", "3mx7_A"):
            bw = pd.read_csv(ROOT / "05-analysis/pilot_2027-01-01/results/pilot_continuous_latent_metrics.csv")
            tok = pd.read_csv(ROOT / "05-analysis/pilot_2027-01-01/results" / f"{prot}_rdet_full100.csv")
            d = pd.DataFrame({"protein": prot, "residue_index": np.arange(len(tok)), "resid": tok.resid.values, "resname": tok.resname.values, "rdet": tok.rdet.values})
            bw = bw[bw.protein == prot][["residue_index", "BW_z"]].reset_index(drop=True)
            d["BW_z"] = bw.BW_z.values
        else:
            lat = pd.read_csv(RES / "inherited_extra_scan/latent" / f"{prot}_continuous_latent.csv")
            tok = pd.read_csv(RES / "inherited_extra_scan" / f"{prot}_token_stability.csv")
            d = pd.DataFrame({"protein": prot, "residue_index": np.arange(len(tok)), "resid": tok.resid.values, "resname": tok.resname.values, "rdet": tok.L0_rdet_ge100.values})
            d["BW_z"] = lat.BW_z.values[:len(d)]
        cov = pd.read_csv(COV / f"{prot}_conventional_covariates.csv")
        d = d.merge(cov[["residue_index", "CA_RMSF_A", "chi1_circvar", "chi1_zero_filled", "has_chi1", "rsa_median"]], on="residue_index", how="left")
        rows.append(d)
    return pd.concat(rows, ignore_index=True)


def fit(df, cols):
    D = pd.get_dummies(df.protein, drop_first=False, dtype=float)
    X = np.column_stack([D.to_numpy(), df[cols].to_numpy(float)])
    y = np.log(df.BW_z.to_numpy(float))
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    fitted = X @ beta
    r2 = 1 - ((y - fitted) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    return beta, y - fitted, float(r2)


def cliffs_delta(a, b):
    # P(a>b)-P(a<b), a cases, b controls
    diff = a[:, None] - b[None, :]
    return float(((diff > 0).sum() - (diff < 0).sum()) / diff.size)


def main():
    df = load()
    df["log_RMSF"] = np.log(df.CA_RMSF_A)
    rec = {"n_residues": int(len(df)), "model_r2": {}, "coefficients": {}, "proteins": {}}
    _, r0, r2_0 = fit(df, [])
    _, r1, r2_1 = fit(df, ["log_RMSF"])
    cols2 = ["log_RMSF", "chi1_zero_filled", "has_chi1", "rsa_median"]
    beta2, r2res, r2_2 = fit(df, cols2)
    rec["model_r2"] = {"M0_protein_intercepts_only": r2_0, "M0_plus_log_RMSF": r2_1, "M2_plus_chi1_RSA": r2_2}
    rec["coefficients"]["M2"] = {"protein_intercepts": beta2[:4].tolist(), **dict(zip(cols2, beta2[4:].tolist()))}
    df["M1_residual"] = r1 - r1.mean()
    df["M2_residual"] = r2res
    for prot, g in df.groupby("protein"):
        g = g.copy()
        g["M2_resid_z"] = (g.M2_residual - g.M2_residual.mean()) / g.M2_residual.std(ddof=1)
        df.loc[g.index, "M2_resid_z"] = g["M2_resid_z"]
        a, b = g.loc[g.rdet, "M2_resid_z"], g.loc[~g.rdet, "M2_resid_z"]
        q90 = g.M2_resid_z.quantile(.90)
        rec["proteins"][prot] = {
            "n": int(len(g)), "n_rdet": int(g.rdet.sum()), "mean_RMSF": float(g.CA_RMSF_A.mean()),
            "mean_chi1_nonmissing": float(g.chi1_circvar.mean()), "mean_RSA": float(g.rsa_median.mean()),
            "global_only_R2": float(fit(g, [])[2]),
            "rho_BWz_with_chi1": float(spearmanr(g.BW_z, g.chi1_zero_filled).statistic),
            "rho_BWz_with_RSA": float(spearmanr(g.BW_z, g.rsa_median).statistic),
            "M2_resid_rdet_median_z": float(a.median()), "M2_resid_other_median_z": float(b.median()),
            "M2_resid_rdet_mean_z": float(a.mean()), "M2_resid_other_mean_z": float(b.mean()),
            "M2_resid_cliffs_delta": cliffs_delta(a.to_numpy(), b.to_numpy()),
            "MW_one_sided_p": float(mannwhitneyu(a, b, alternative="greater").pvalue),
            "rdet_in_M2_resid_top10pct": int((g.rdet & (g.M2_resid_z >= q90)).sum()),
            "n_top10pct": int((g.M2_resid_z >= q90).sum()),
        }
    rec["pooled"] = {
        "spearman_M2_resid_with_logRMSF": float(spearmanr(df.M2_residual, df.log_RMSF).statistic),
        "spearman_M2_resid_with_chi1": float(spearmanr(df.M2_residual, df.chi1_zero_filled).statistic),
        "spearman_M2_resid_with_RSA": float(spearmanr(df.M2_residual, df.rsa_median).statistic),
    }
    df.to_csv(OUT / "bwz_multivariate_residuals.csv", index=False)
    (OUT / "summary.json").write_text(json.dumps(rec, indent=2), encoding="utf-8")
    print(json.dumps(rec, indent=2))


if __name__ == "__main__":
    main()
