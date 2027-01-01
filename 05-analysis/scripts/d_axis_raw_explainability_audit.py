#!/usr/bin/env python3
"""Old-data nuance follow-up: how much of the discordant D=E-A axis can existing raw structural/chemical descriptors explain?

Tier 0 explanatory, corrected canonical old data only, in-sample three discovery proteins.
Bounded negative/bounding analysis, not a search for a positive subgroup. Outputs
05-analysis/results/slae_panel/d_axis_raw_explainability.md/.json.
"""
from __future__ import annotations
import json, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "05-analysis" / "results" / "slae_panel"


def lopo_r2(df, out, cols):
    X = pd.get_dummies(df[["chain"] + cols], columns=["chain"], drop_first=True, dtype=float).to_numpy()
    y = df[out].to_numpy(); pred = np.empty(len(df))
    for tr, te in LeaveOneGroupOut().split(X, y, df.chain):
        pred[te] = LinearRegression().fit(X[tr], y[tr]).predict(X[te])
    return float(r2_score(y, pred))


def main():
    m = pd.read_csv(OUT / "cross_model_disagreement_with_chi123.csv")
    g = pd.read_csv(OUT / "backbone_geometry_collective_profiles.csv")[["chain", "residue_index", "dssp_H_occ", "dssp_E_occ", "ca_pca_top10_var_fraction", "ca_pca_top10_rms_A", "ca_pca_top1_var_fraction"]]
    p = pd.read_csv(OUT / "hbond_contact_group_profiles.csv")[["chain", "residue_index", "bb_degree_total_mean", "bb_acceptor_degree_mean", "sc_pack_partner_count_mean", "sc_pack_persistent_partners_ge50", "sc_polar_partner_count_mean", "sc_polar_persistent_partners_ge50"]]
    d = m.merge(g, on=["chain", "residue_index"], how="left", validate="one_to_one").merge(p, on=["chain", "residue_index"], how="left", validate="one_to_one")
    d["Cstd"] = (d.resid_z + d.slae_angular_resid_z) / 2.0
    d["Dstd"] = d.resid_z - d.slae_angular_resid_z
    for c in ["Cstd", "Dstd"]:
        d[c + "_z"] = (d[c] - d[c].mean()) / d[c].std(ddof=1)
    d["side_over_ca"] = d.sidechain_heavy_RMSF_A / d.CA_RMSF_A
    d["side_minus_ca"] = d.sidechain_heavy_RMSF_A - d.CA_RMSF_A
    feats = ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "side_over_ca", "side_minus_ca", "chi1_circvar_mean", "chi2_circvar_mean", "chi3_circvar_mean", "dssp_H_occ", "dssp_E_occ", "ca_pca_top10_var_fraction", "ca_pca_top10_rms_A", "ca_pca_top1_var_fraction", "bb_degree_total_mean", "bb_acceptor_degree_mean", "sc_pack_partner_count_mean", "sc_pack_persistent_partners_ge50", "sc_polar_partner_count_mean", "sc_polar_persistent_partners_ge50", "chi1_circvar"]
    summary = {"tier": "Tier 0 explanatory old-data bounding analysis; in-sample three discovery proteins; no new experiments/external data", "data": ["cross_model_disagreement_with_chi123.csv", "backbone_geometry_collective_profiles.csv", "hbond_contact_group_profiles.csv"], "script": "05-analysis/scripts/d_axis_raw_explainability_audit.py", "univariate_spearman": {}, "blocks": {}}
    lines = ["# How much of the discordant D=E−A axis can existing raw descriptors explain?", "", "Date: 2027-01-02 (goal round 11 old-data nuance follow-up; no new experiments/external data). **Tier 0 explanatory bounding/negative analysis, in-sample three discovery proteins.** Script `05-analysis/scripts/d_axis_raw_explainability_audit.py`; JSON `d_axis_raw_explainability.json`. Corrected canonical residuals + already-computed raw descriptor tables (round1/3/4): DSSP occupancy, Cα collective PCA, backbone H-bond proxy degree, side-chain polar/packing contacts, corrected χ1–χ3 torsion amplitude, raw mobility/exposure. E=`resid_z`, A=`slae_angular_resid_z`, C=(E+A)/2, D=E−A; C/D standardized for block models. No new measurements.", ""]
    lines += ["## 1. Univariate Spearman with raw descriptors: D associations are all weak", "", "| Raw descriptor | n | Spearman with D | Spearman with C |", "|---|---:|---:|---:|"]
    for f in feats:
        if f not in d.columns:
            continue
        s = d[[f, "Dstd", "Cstd"]].dropna(); rd = float(spearmanr(s[f], s["Dstd"]).statistic); rc = float(spearmanr(s[f], s["Cstd"]).statistic); summary["univariate_spearman"][f] = {"n": int(len(s)), "D_rho": rd, "C_rho": rc}; lines.append(f"| {f} | {len(s)} | {rd:+.3f} | {rc:+.3f} |")
    lines += ["", "Largest raw univariate associations with D: χ3 circular variance −0.170 (n=98 only), sidechain-minus-Cα RMSF −0.127, raw sidechain RMSF −0.121, χ2 circular variance −0.118 (n=247), side_minus_ca/side_over_ca ~−.12; all |ρ|≤.17 and small. C raw associations are also weak (max sidechain-minus-Cα RMSF +.141, sidechain RMSF +.101, polar partner count +.104). Raw backbone H-bond degree, polar/packing contacts, DSSP helix/strand occupancy and collective Cα PCA are essentially uncorrelated with D (|ρ|≤.07). For comparison, D vs raw continuous ENSEMBITS divergence BW_z is +.399 and C vs BW_z +.583 (round10); the model-specific ENS continuous divergence variable is the only moderately related quantity among everything examined, and it is same-encoder, not an external raw physical descriptor.", ""]
    blocks = {"mobility/exposure": ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "side_over_ca"], "secondary/collective": ["dssp_H_occ", "dssp_E_occ", "ca_pca_top10_var_fraction", "ca_pca_top10_rms_A"], "contact/H-bond": ["bb_degree_total_mean", "sc_pack_partner_count_mean"], "core raw all": ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "side_over_ca", "dssp_H_occ", "dssp_E_occ", "ca_pca_top10_var_fraction", "ca_pca_top10_rms_A", "bb_degree_total_mean", "sc_pack_partner_count_mean"]}
    lines += ["## 2. OLS variance explained by raw descriptor blocks (protein FE; HC3 inference descriptive)", "", "Outcome standardized C_z or D_z. LOPO = leave-one-protein-out cross-validated R²; negative means worse than predicting the left-out protein mean.", "", "| Outcome | Raw block | n | in-sample R² | adjusted R² | LOPO R² |", "|---|---|---:|---:|---:|---:|"]
    for out in ["Cstd_z", "Dstd_z"]:
        summary["blocks"][out] = {}
        for name, cols in blocks.items():
            dd = d.dropna(subset=cols + [out]).copy(); r = smf.ols(out + " ~ " + " + ".join(cols) + " + C(chain)", data=dd).fit(cov_type="HC3"); lr = lopo_r2(dd, out, cols)
            summary["blocks"][out][name] = {"n": int(r.nobs), "in_sample_R2": float(r.rsquared), "adjusted_R2": float(r.rsquared_adj), "LOPO_R2": lr}; lines.append(f"| {out} | {name} | {int(r.nobs)} | {r.rsquared:.3f} | {r.rsquared_adj:.3f} | {lr:+.3f} |")
    lines += ["", "For D_z, mobility/exposure explains only R² .027 (LOPO +.012); secondary/collective R² .006 (LOPO −.043); contact/H-bond R² .010 (LOPO −.009); the combined core raw block R² .054, adjusted .023, LOPO **−.082** (overfits and does not generalize across proteins). For C_z, core raw block R² .114, adjusted .085, LOPO +.042 (small but positive out-of-sample signal) — consistent with N9 that C has a weak raw mobility/exposure component beyond ENS continuous/token variance, but still far below BW_z/token explanatory levels. Individual core coefficients (e.g. CA RMSF/PCA RMS for C; RSA/packing for D) are conditional among correlated descriptors and small overall; they are not interpreted as mechanism.", ""]
    # extended torsion subset
    ext = ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "dssp_H_occ", "dssp_E_occ", "ca_pca_top10_var_fraction", "ca_pca_top10_rms_A", "bb_degree_total_mean", "sc_pack_partner_count_mean", "chi1_circvar_mean", "chi2_circvar_mean", "chi3_circvar_mean"]
    d2 = d.dropna(subset=ext + ["Cstd_z", "Dstd_z"]).copy()
    summary["extended_torsion_subset"] = {"n": int(len(d2)), "group_n": d2.group.value_counts().to_dict(), "outcomes": {}}
    lines += ["## 3. Extended set including χ1/χ2/χ3 torsional amplitude (availability-limited subset)", "", f"Only residues carrying all three side-chain torsions have complete χ1–χ3 values: n={len(d2)} (DHFR36/RNase30/2pu9 32), strongly selected toward long polar/charged side chains. In-sample fit and LOPO:", "", "| Outcome | n | in-sample R² | adjusted R² | LOPO R² |", "|---|---:|---:|---:|---:|"]
    for out in ["Cstd_z", "Dstd_z"]:
        r = smf.ols(out + " ~ " + " + ".join(ext) + " + C(chain)", data=d2).fit(cov_type="HC3"); lr = lopo_r2(d2, out, ext); summary["extended_torsion_subset"]["outcomes"][out] = {"in_sample_R2": float(r.rsquared), "adjusted_R2": float(r.rsquared_adj), "LOPO_R2": lr}; lines.append(f"| {out} | {int(r.nobs)} | {r.rsquared:.3f} | {r.rsquared_adj:.3f} | {lr:+.3f} |")
    lines += ["", "The extended torsion set raises in-sample fit (C R² .354, D .184) but LOPO is severely negative (C −.237, D −.374): with only 98 selected residues and 12 correlated descriptors this is overfitting, not evidence that torsions explain D. No credible out-of-sample raw-descriptor model for D emerges.", ""]
    lines += ["## 4. What this bounds / means (Tier 0 explanatory)", "", "1. **D is not strongly aligned with any raw structural/chemical descriptor already measured.** Across exposure, backbone/sidechain mobility, DSSP secondary structure, collective Cα modes, backbone H-bond proxy, side-chain polar contacts, packing contacts and χ1–χ3 amplitude, the largest univariate |Spearman| with D is ~.17 (χ3 only n98), and a combined core raw block explains only ~5% in-sample with negative cross-protein LOPO. Thus the relatively token-independent discordant axis D is also not simply a known conventional flexibility/exposure/structure axis.", "2. **Possible meanings of D:** (a) representation-specific sensitivity/noise of ENSEMBITS vs SLAE that has no counterpart in our raw descriptors (maybe latent geometric differences not captured by scalar RMSF/DSSP/contact proxies); (b) a real physical modality contrast (e.g. backbone-collective vs side-chain-chemical environments) whose informative signal is not captured by the specific one-dimensional raw proxies we have; (c) residualization artifacts from separate log-BW residual models for ENS and SLAE. Old data cannot choose among these.", "3. **What would be needed to decide:** independent trajectories/held-out proteins for out-of-sample replication of D’s structure; alternative checkpoints or representation ablations to test encoder-specific sensitivity; richer raw backbone/collective geometry or experimental dynamics order parameters to see if D tracks a real physical mode. Not more in-sample feature combinations on these 393 residues—the LOPO already shows that path overfits.", "4. **Qualifies the project narrative:** shared C is the defensible moderate measurement-level signal, with dominant relation to ENS continuous latent dispersion BW_z (N9) and small token-shadow/raw mobility components. D is an orthogonal, largely token-independent but currently physically unexplained model-discordance axis; it should be presented as an open question/possible representation-specific sensitivity, not as evidence for a hidden mechanism. Tier 0 only; no new experiments/external data; no mechanism upgrade.", "", "Outputs: `d_axis_raw_explainability.json`, this Markdown summary, script `05-analysis/scripts/d_axis_raw_explainability_audit.py`.", ""]
    (OUT / "d_axis_raw_explainability.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "d_axis_raw_explainability.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote d_axis_raw_explainability.json/.md")


if __name__ == "__main__":
    main()
