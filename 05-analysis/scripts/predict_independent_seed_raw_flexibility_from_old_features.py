#!/usr/bin/env python3
"""Quick exploratory external-seed prediction test (goal round 41): predict raw per-residue CA RMSF in the completed INDEPENDENT seed20271101 from old discovery-DHFR candidate features.

Target is model-free raw new-run flexibility (aligned P100 CA RMSF), not a frozen temporal-wave score. Predictors are old discovery-DHFR candidate features only (no new-run features). Single protein n159; spatial autocorrelation; exploratory incremental test beyond old raw flexibility/RSA. Not validated biomarker/mechanism. Also saves new-seed residue raw targets.
"""
from __future__ import annotations
import importlib.util, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "05-analysis/results/prediction_pilot"
valp = ROOT / "05-analysis/dhfr_validation/run_frozen_dhfr_validation.py"
spec = importlib.util.spec_from_file_location("val", valp); val = importlib.util.module_from_spec(spec); spec.loader.exec_module(val)
rdir = ROOT / "05-analysis/dhfr_validation/new_md/ecoli_3dau_amber14_seed20271101_100ns"
r = val.load_run(rdir); pidx = np.arange(9, 1000, 10)
phi = r["phi"][pidx]; psi = r["psi"][pidx]; cvphi = np.full(159, np.nan); cvpsi = np.full(159, np.nan)
for k, (kind, ang, res) in enumerate([("phi", phi, r["phi_res"]), ("psi", psi, r["psi_res"])]):
    for j, ri in enumerate(res): (cvphi if kind == "phi" else cvpsi)[ri] = 1 - np.abs(np.exp(1j * ang[:, j]).mean())
names = [rr.name for rr in [x for x in __import__("mdtraj").load_topology(str(rdir / "equilibrated.pdb")).residues if x.is_protein]]
tgt = pd.DataFrame({"residue_index": np.arange(159), "resid": np.arange(1, 160), "resname": names, "new_raw_CA_RMSF_A": r["rmsf"], "new_raw_phi_circvar": cvphi, "new_raw_psi_circvar": cvpsi})
tgt.to_csv(OUT / "dhfr_independent_seed20271101_residue_raw_targets.csv", index=False)
old = pd.read_csv(OUT / "candidate_predictive_features_discovery_n393.csv"); old = old[old.chain == "3dau_A"].copy(); d = old.merge(tgt.drop(columns=["resname"]), on="residue_index", how="inner"); assert len(d) == 159
y = d.new_raw_CA_RMSF_A.to_numpy(float); base = ["CA_RMSF_A", "rsa_median", "sidechain_heavy_RMSF_A"]
# baseline model on complete cases
dd = d.dropna(subset=base + ["slae_angular_resid_z", "resid_z"]).copy(); yy = dd.new_raw_CA_RMSF_A.to_numpy(float)
r0 = smf.ols("new_raw_CA_RMSF_A ~ CA_RMSF_A + rsa_median + sidechain_heavy_RMSF_A", data=dd).fit(cov_type="HC3")
def blocked_r2(cols, alpha=1.0):
    X = dd[cols].to_numpy(float); yv = yy; pred = np.empty(len(yv)); folds = np.array_split(np.arange(len(yv)), 10)
    for te in folds:
        tr = np.setdiff1d(np.arange(len(yv)), te); model = make_pipeline(StandardScaler(), Ridge(alpha=alpha)); model.fit(X[tr], yv[tr]); pred[te] = model.predict(X[te])
    return float(1 - ((yv - pred) ** 2).sum() / ((yv - yv.mean()) ** 2).sum())
b0 = blocked_r2(base)
features = ["BW_z", "resid_z", "slae_angular_resid_z", "shape_E_sd", "shape_A_sd", "shape_C_sd", "shape_D_sd", "shape_D_max_abs", "shape_D_frac_abs_gt1p5", "shape_D_sign_flips", "shape_E_lag1_autocorr", "shape_A_lag1_autocorr", "shape_peak_lead_A_minus_E_windows", "shape_E_slope_per_ns", "shape_A_slope_per_ns", "shape_E_range", "shape_A_range", "ens_between_rot_rms", "ens_within_rot_rms", "ens_rot_bw_ratio", "ens_between_trans_rms_A", "ens_trans_bw_ratio", "ens_between_dih_rms", "ens_dih_bw_ratio", "ens_knn_turnover"]
summary = {"tier": "Exploratory single-independent-seed external raw-flexibility prediction from old discovery features; explanatory only; one protein n159, no multiple-comparison/predictive claim", "independent_target": "seed20271101 aligned P100 raw CA RMSF per residue; model-free target", "n": int(len(d)), "baseline_features": base, "baseline_R2": float(r0.rsquared), "baseline_blocked_CV_R2": b0, "correlations_new_raw_RMSF": {}, "increment_single_feature": {}, "top_candidates": []}
for f in features + base:
    z = d[[f, "new_raw_CA_RMSF_A"]].dropna(); rho = float(spearmanr(z[f], z.new_raw_CA_RMSF_A).statistic); summary["correlations_new_raw_RMSF"][f] = {"rho": rho, "n": int(len(z))}
# partial correlation controlling base via rank residual
R = np.column_stack([np.ones(len(dd)), dd[base].rank().to_numpy()]); ry = pd.Series(yy).rank().to_numpy() - R @ np.linalg.lstsq(R, pd.Series(yy).rank().to_numpy(), rcond=None)[0]
summary["partial_spearman_given_baseline"] = {}
for f in features:
    if f not in dd or dd[f].notna().sum() == 0: continue
    rx = pd.Series(dd[f]).rank().to_numpy() - R @ np.linalg.lstsq(R, pd.Series(dd[f]).rank().to_numpy(), rcond=None)[0]; pr = float(pearsonr(rx, ry)[0]); summary["partial_spearman_given_baseline"][f] = pr
# models add feature one at a time baseline+feature using HC3 complete cases; blocked CV delta
for f in features:
    if f not in dd or dd[f].notna().sum() == 0: continue
    try:
        rr = smf.ols("new_raw_CA_RMSF_A ~ CA_RMSF_A + rsa_median + sidechain_heavy_RMSF_A + " + f, data=dd).fit(cov_type="HC3"); cv = blocked_r2(base + [f]); rec = {"coef": float(rr.params[f]), "p_HC3": float(rr.pvalues[f]), "delta_R2": float(rr.rsquared - r0.rsquared), "blocked_CV_R2": cv, "delta_CV_R2": cv - b0}; summary["increment_single_feature"][f] = rec
    except Exception as e: summary["increment_single_feature"][f] = {"error": str(e)}
# choose top by |partial| descriptive list
for f, v in sorted(summary["partial_spearman_given_baseline"].items(), key=lambda kv: -abs(kv[1]))[:8]: summary["top_candidates"].append({"feature": f, "partial_spearman": v, **summary["increment_single_feature"].get(f, {})})
(OUT / "independent_seed_raw_flexibility_prediction_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
print("baseline R2", r0.rsquared, "blockedCV", b0); print("top candidates:", json.dumps(summary["top_candidates"], indent=1)); print("top raw rho:", sorted(summary["correlations_new_raw_RMSF"].items(), key=lambda kv: -abs(kv[1]["rho"]))[:8])
