#!/usr/bin/env python3
"""Separate continuous ENSEMBITS latent divergence from conventional flexibility.

Pilot + inherited-extra exploratory sample (four proteins). Fits pooled
log(BW_z) ~ protein intercepts + log(local C-alpha RMSF), i.e. removes both
protein-level global dynamic scale and local backbone flexibility. Tests
whether strict L0 rDET residues still have higher residual BW_z.
This is a pilot Tier-0 residual-signal analysis, not a confirmatory model.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "05-analysis" / "results" / "residual_bwz_pilot4"
OUT.mkdir(parents=True, exist_ok=True)

SPECS = {
    "2qev_A": ("04-data/derived/pilot_backbone_full100", "05-analysis/pilot_2027-01-01/results/pilot_continuous_latent_metrics.csv", "pilot_rdet"),
    "3mx7_A": ("04-data/derived/pilot_backbone_full100", "05-analysis/pilot_2027-01-01/results/pilot_continuous_latent_metrics.csv", "pilot_rdet"),
    "1utg_A": ("04-data/derived/inherited_extra", "05-analysis/results/inherited_extra_scan/latent/1utg_A_continuous_latent.csv", "inherited_scan"),
    "4xo1_A": ("04-data/derived/inherited_extra", "05-analysis/results/inherited_extra_scan/latent/4xo1_A_continuous_latent.csv", "inherited_scan"),
}


def main():
    rows = []
    for prot, (bb, bwfile, flagtype) in SPECS.items():
        rms = []
        for r in (1, 2, 3):
            c = np.load(ROOT / bb / f"{prot}_R{r}_100ns_p100_bb.npy")
            ca = c[:, :, 1, :].astype(float)
            rms.append(np.sqrt(((ca - ca.mean(0)) ** 2).sum(-1).mean(0)))
        rmsf = np.mean(rms, axis=0)
        bw = pd.read_csv(ROOT / bwfile)
        L = min(len(rmsf), len(bw))
        d = pd.DataFrame({"protein": prot, "residue_index": np.arange(L), "CA_RMSF_A": rmsf[:L], "BW_z": bw["BW_z"].values[:L]})
        if flagtype == "pilot_rdet":
            t = pd.read_csv(ROOT / "05-analysis/pilot_2027-01-01/results" / f"{prot}_rdet_full100.csv")
            d["rdet"] = t["rdet"].values[:L]
            d["resid"] = t.resid.values[:L]
            d["resname"] = t.resname.values[:L]
        else:
            t = pd.read_csv(ROOT / "05-analysis/results/inherited_extra_scan" / f"{prot}_token_stability.csv")
            d["rdet"] = t["L0_rdet_ge100"].values[:L]
            d["resid"] = t.resid.values[:L]
            d["resname"] = t.resname.values[:L]
        d["protein_mean_RMSF_A"] = rmsf.mean()
        d["log_BW_z"] = np.log(d.BW_z)
        d["log_RMSF"] = np.log(d.CA_RMSF_A)
        rows.append(d)
    df = pd.concat(rows, ignore_index=True)
    # Pooled OLS: protein fixed intercepts + local log RMSF.
    X = pd.get_dummies(df.protein, drop_first=False, dtype=float).to_numpy()
    X = np.column_stack([X, df.log_RMSF.to_numpy()])
    y = df.log_BW_z.to_numpy()
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    fitted = X @ beta
    df["log_BW_z_residual"] = y - fitted
    # Standardize residual within protein for comparable z.
    df["residual_z_within_protein"] = df.groupby("protein").log_BW_z_residual.transform(lambda s: (s - s.mean()) / s.std(ddof=1))
    rec = {"model": "log(BW_z) ~ protein fixed intercepts + log(local CA_RMSF_P100_A)", "n_residues": int(len(df)), "beta_log_RMSF": float(beta[-1]), "r2": float(1 - ((y - fitted) ** 2).sum() / ((y - y.mean()) ** 2).sum()), "proteins": {}}
    for prot, g in df.groupby("protein"):
        a = g.loc[g.rdet, "residual_z_within_protein"]
        b = g.loc[~g.rdet, "residual_z_within_protein"]
        q90 = g.residual_z_within_protein.quantile(.9)
        rec["proteins"][prot] = {
            "n": int(len(g)), "n_rdet": int(g.rdet.sum()), "protein_mean_RMSF_A": float(g.protein_mean_RMSF_A.iloc[0]),
            "BW_z_median_all": float(g.BW_z.median()),
            "rho_BWz_localRMSF": float(spearmanr(g.BW_z, g.CA_RMSF_A).statistic),
            "rho_residual_BWz_localRMSF": float(spearmanr(g.residual_z_within_protein, g.CA_RMSF_A).statistic),
            "rdet_residual_z_median": float(a.median()), "other_residual_z_median": float(b.median()),
            "mannwhitney_one_sided_p_rdet_gt_other": float(mannwhitneyu(a, b, alternative="greater").pvalue),
            "rdet_in_residual_top10pct": int((g.rdet & (g.residual_z_within_protein >= q90)).sum()),
            "rdet_residual_z": g.loc[g.rdet, ["resid", "resname", "residual_z_within_protein"]].to_dict("records"),
        }
    df.to_csv(OUT / "bwz_flexibility_residuals.csv", index=False)
    (OUT / "residual_summary.json").write_text(json.dumps(rec, indent=2), encoding="utf-8")
    print(json.dumps(rec, indent=2))


if __name__ == "__main__":
    main()
