#!/usr/bin/env python3
"""Old-data nuance follow-up: what are continuous C=(E+A)/2 and D=E-A, and how do they relate to structure, raw mobility, and discrete-token instability?

Tier 0 exploratory, descriptive, in-sample three discovery proteins. Uses corrected canonical
old data only; no new experiments/external data. E = ENS continuous-latent residual z,
A = SLAE angular-plasticity residual z. D is computed E-A and verified against canonical D.
Outputs: 05-analysis/results/slae_panel/continuous_scores_interpretation.md/.json
"""
from __future__ import annotations
import json, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr, kruskal
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "05-analysis" / "results" / "slae_panel"
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]


def lopo_r2(df, out, cols):
    X = pd.get_dummies(df[["chain"] + cols], columns=["chain"], drop_first=True, dtype=float).to_numpy()
    y = df[out].to_numpy(); preds = np.empty(len(df))
    for tr, te in LeaveOneGroupOut().split(X, y, df.chain):
        preds[te] = LinearRegression().fit(X[tr], y[tr]).predict(X[te])
    return float(r2_score(y, preds))


def main():
    m = pd.read_csv(OUT / "cross_model_disagreement_with_chi123.csv")
    g = pd.read_csv(OUT / "backbone_geometry_collective_profiles.csv")[["chain", "residue_index", "dssp_H_occ", "dssp_E_occ"]]
    d = m.merge(g, on=["chain", "residue_index"], how="left", validate="one_to_one")
    for lvl in ["L1", "L2"]:
        parts = []
        for c in PROTS:
            t = pd.read_csv(ROOT / "05-analysis" / "results" / "panel_scan" / f"{c}_token_stability.csv")
            parts.append(t[["residue_index", f"{lvl}_min_half_agreement", f"{lvl}_full_divergent"]].assign(chain=c))
        d = d.merge(pd.concat(parts).rename(columns={f"{lvl}_min_half_agreement": f"{lvl}_agree", f"{lvl}_full_divergent": f"{lvl}_div"}), on=["chain", "residue_index"], how="left", validate="one_to_one")
    d["Craw"] = (d.resid_z + d.slae_angular_resid_z) / 2.0
    d["Draw"] = d.resid_z - d.slae_angular_resid_z
    assert float(np.max(np.abs(d.Draw - d.D))) < 1e-12
    d["SS"] = np.where(d.dssp_H_occ >= 0.5, "helix", np.where(d.dssp_E_occ >= 0.5, "strand", "coil"))
    for c in ["resid_z", "slae_angular_resid_z", "Craw", "Draw"]:
        d[c + "_z"] = (d[c] - d[c].mean()) / d[c].std(ddof=1)
    d["C_z"] = d["Craw_z"]; d["D_z"] = d["Draw_z"]
    for a, b in [("L0_full_divergent", "L0divf"), ("L1_div", "L1divf"), ("L2_div", "L2divf")]:
        d[b] = d[a].astype(float)
    summary = {"tier": "Tier 0 exploratory descriptive, in-sample three discovery proteins; no new experiments/external data", "data": ["cross_model_disagreement_with_chi123.csv", "backbone_geometry_collective_profiles.csv", "panel_scan/*_token_stability.csv"], "script": "05-analysis/scripts/continuous_scores_nuance_audit.py", "definitions": {"C": "(ENS resid_z + SLAE angular resid_z)/2", "D": "ENS resid_z - SLAE angular resid_z", "D_calc_vs_canonical_max_abs_diff": float(np.max(np.abs(d.Draw - d.D)))}}
    lines = ["# Continuous C=(E+A)/2 and D=E−A: what the old residuals actually separate", "", "Date: 2027-01-01 (goal round 9, old-data nuance follow-up; no new experiments/external data). **Tier 0 exploratory descriptive, in-sample three discovery proteins.** Script `05-analysis/scripts/continuous_scores_nuance_audit.py`; JSON `continuous_scores_interpretation.json`. Inputs corrected canonical residuals, round4 DSSP, existing L0/L1/L2 token-stability tables. E=`resid_z` (ENS continuous-latent residual), A=`slae_angular_resid_z` (SLAE angular residual), C=(E+A)/2 shared/in-phase score, D=E−A signed discordance (positive ENS-dominant). D_calc matches canonical D to <1e-12. No superseded values.", ""]
    # 1 orthogonality
    lines += ["## 1. Shared C and discordant D are orthogonal axes; most variance is discordant", "", "| Score | overall mean | SD (ddof1) | per-protein SD DHFR / RNase / 2pu9 |", "|---|---:|---:|---|"]
    summary["distributions"] = {}
    for c in ["resid_z", "slae_angular_resid_z", "Craw", "Draw"]:
        sd = float(d[c].std(ddof=1)); psd = d.groupby("chain")[c].std().to_dict(); summary["distributions"][c] = {"mean": float(d[c].mean()), "sd": sd, "protein_sd": {k: float(v) for k, v in psd.items()}}
        lines.append(f"| {c.replace('Craw','C').replace('Draw','D')} | {d[c].mean():+.4f} | {sd:.3f} | {psd['3dau_A']:.3f} / {psd['7rsa_A']:.3f} / {psd['2pu9_A']:.3f} |")
    pc = float(np.corrcoef(d.Craw, d.D)[0, 1]); sc = float(spearmanr(d.Craw, d.D).statistic)
    summary["C_D_orthogonality"] = {"pearson": pc, "spearman": sc}
    lines += ["", f"Pearson Corr(C,D)={pc:+.2e} (Spearman {sc:+.4f}). Because E and A have equal variance (both SD .997), Cov(C,D)=(Var(E)−Var(A))/4≈0 is algebraic, not a discovery. C=(E+A)/2 has SD only **0.824**, D=E−A has SD **1.124**: the shared in-phase component is compressed by positive E–A coupling, while the model-discordant contrast is larger. C and D are near-independent coordinates—Agreement and Disagreement are not two ends of one axis.", ""]
    # 2 structure
    lines += ["## 2. Continuous C and D are linearly neutral to secondary structure; helix/coil contrast is a tail phenomenon", "", "| SS | n | ENS E mean (SD) | SLAE A mean (SD) | C mean (SD) | D mean (SD) |", "|---|---:|---:|---:|---:|---:|"]
    summary["by_SS"] = {}
    for ss in ["helix", "strand", "coil"]:
        sub = d[d.SS == ss]; rec = {"n": int(len(sub))}
        row = []
        for c in ["resid_z", "slae_angular_resid_z", "Craw", "Draw"]:
            rec[c] = {"mean": float(sub[c].mean()), "sd": float(sub[c].std(ddof=1))}; row.append(f"{sub[c].mean():+.3f} ({sub[c].std():.3f})")
        summary["by_SS"][ss] = rec; lines.append(f"| {ss} | {len(sub)} | " + " | ".join(row) + " |")
    lines += ["", "| Score | Kruskal–Wallis p across SS classes | eta² (between-SS / total) | Spearman vs DSSP H_occ |", "|---|---:|---:|---:|"]
    for c in ["resid_z", "slae_angular_resid_z", "Craw", "Draw"]:
        groups = [x[c].to_numpy(float) for _, x in d.groupby("SS")]; h, p = kruskal(*groups); ss_between = sum(len(x) * (x.mean() - d[c].mean()) ** 2 for x in groups); eta2 = ss_between / ((d[c] - d[c].mean()) ** 2).sum(); rho = float(spearmanr(d[c], d.dssp_H_occ).statistic)
        summary.setdefault("SS_tests", {})[c] = {"kruskal_H": float(h), "p": float(p), "eta2": float(eta2), "spearman_H_occ": rho}; lines.append(f"| {c.replace('Craw','C').replace('Draw','D')} | {p:.3f} | {eta2:.5f} | {rho:+.3f} |")
    lines += ["", "Helix vs coil, ENS-only helix-rich (12/18=66.7% vs other 28.3%, Fisher OR5.07 p=.0012) and SLAE/both coil-rich are therefore **threshold-tail composition differences**, not a linear shift of continuous E, A, C or D with helix occupancy. This strongly supports reading the four ENS-only/SLAE-only/both/other groups as quadrants/tails of a continuous distribution whose structural correlates differ mainly in the tails; continuous C/D are structurally near-neutral in bulk.", ""]
    # 3 correlations
    cols = ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "chi1_circvar", "BW_z", "dssp_H_occ", "dssp_E_occ", "L0_min_half_agreement", "L0_full_divergent", "L1_agree", "L1_div", "L2_agree", "L2_div"]
    lines += ["## 3. Spearman correlations: C is more token-coupled; D is more mobility-contrast-like but weak", "", "| Variable | E (ENS resid) | A (SLAE resid) | C shared | D discordant | n |", "|---|---:|---:|---:|---:|---:|"]
    summary["correlations"] = {}
    for c in cols:
        rec = {"n": int(d[[c]].dropna().shape[0])}; cells = []
        for out in ["resid_z", "slae_angular_resid_z", "Craw", "Draw"]:
            s = d[[out, c]].dropna(); rho = float(spearmanr(s[out], s[c]).statistic); rec[out] = rho; cells.append(f"{rho:+.3f}")
        summary["correlations"][c] = rec; lines.append(f"| {c} | " + " | ".join(cells) + f" | {rec['n']} |")
    lines += ["", "Key readings: C tracks discrete-token instability far more than D (L0 full-token divergence ρ +.371 vs +.088; L1 divergence +.233 vs +.132; L2 divergence +.260 vs +.144; half-set agreements negative for C −.167/−.128/−.133 vs D near zero). C also weakly positive with raw sidechain-heavy RMSF +.101, while D is weakly negative −.121. Raw BW_z correlates with both E (+.719) and to a lesser degree A (+.254), so C +.583 > D +.399. RSA/Cα RMSF/χ1 associations with both C,D are small (|ρ|≤.11).", ""]
    # per protein correlations
    lines += ["### Per-protein Spearman with token divergence / sidechain mobility / helix occupancy", "", "| Protein | Score | L0 divergence | L1 divergence | L2 divergence | L0 agreement | raw sidechain RMSF | DSSP H_occ |", "|---|---|---:|---:|---:|---:|---:|---:|"]
    summary["per_protein"] = {}
    for chain in PROTS:
        gp = d[d.chain == chain]
        for out in ["Craw", "Draw"]:
            rec = {}
            for c in ["L0_full_divergent", "L1_div", "L2_div", "L0_min_half_agreement", "sidechain_heavy_RMSF_A", "dssp_H_occ"]:
                s = gp[[out, c]].dropna(); rec[c] = float(spearmanr(s[out], s[c]).statistic)
            summary["per_protein"].setdefault(chain, {})[("C" if out=="Craw" else "D")] = rec
            lines.append(f"| {chain} | {out.replace('Craw','C').replace('Draw','D')} | {rec['L0_full_divergent']:+.3f} | {rec['L1_div']:+.3f} | {rec['L2_div']:+.3f} | {rec['L0_min_half_agreement']:+.3f} | {rec['sidechain_heavy_RMSF_A']:+.3f} | {rec['dssp_H_occ']:+.3f} |")
    lines += ["", "C–token divergence coupling is protein-dependent and strong in RNase A (+.55 L0 divergence) and 2pu9 (+.48), weaker in DHFR (+.18). D–token coupling is consistently weak (+.23 RNase, +.03 DHFR, −.00 2pu9). Sidechain RMSF relation: C +.11/+.16/+.00 (DHFR/RNase/2pu9); D −.10/−.16/−.15 (negative direction in all three but small). C is not simply a physical mobility score; a substantial part of its covariance with token divergence is protein-specific.", ""]
    # 4 variance blocks
    struct = ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "dssp_H_occ", "dssp_E_occ"]
    toks = ["L0_min_half_agreement", "L1_agree", "L2_agree", "L0divf", "L1divf", "L2divf"]
    dd = d.dropna(subset=struct + toks + ["C_z", "D_z"]).copy()
    summary["variance_blocks"] = {"n": int(len(dd)), "blocks": {}}; lines += ["## 4. How much of continuous C vs D is accounted for by conventional structure and token instability?", "", f"n={len(dd)} complete cases. Outcomes standardized (C_z,D_z). OLS in-sample R², adjusted R² and leave-one-protein-out (LOPO) cross-validated R²; protein fixed effects always included. Structure block: RSA, Cα RMSF, raw sidechain RMSF, DSSP helix occupancy, strand occupancy. Token block: L0/L1/L2 half-set agreement + L0/L1/L2 divergence indicators. No causal claim; blocks partly correlated.", "", "| Outcome | Predictors | in-sample R² | adjusted R² | LOPO R² |", "|---|---|---:|---:|---:|"]
    for out in ["C_z", "D_z"]:
        summary["variance_blocks"]["blocks"][out] = {}
        for name, cols_b in [("protein FE only", []), ("structure block", struct), ("token block", toks), ("structure + token", struct + toks)]:
            form = out + " ~ " + (" + ".join(cols_b) + " + " if cols_b else "") + "C(chain)"; r = smf.ols(form, data=dd).fit(cov_type="HC3"); lr = lopo_r2(dd, out, cols_b)
            summary["variance_blocks"]["blocks"][out][name] = {"in_sample_R2": float(r.rsquared), "adjusted_R2": float(r.rsquared_adj), "LOPO_R2": lr, "k_params": int(len(r.params))}
            lines.append(f"| {out} | {name} | {r.rsquared:.3f} | {r.rsquared_adj:.3f} | {lr:+.3f} |")
    lines += ["", "C is moderately accounted for by ENSEMBITS discrete-token instability (token block in-sample R² 0.169, adjusted 0.151, LOPO +0.089); adding conventional structure raises in-sample to 0.195 but does not improve cross-protein prediction (LOPO +0.078). D is largely not accounted for by either block (structure R² 0.030, token R² 0.060, combined 0.081; LOPO ≤+0.015 and combined −0.006). Thus the shared C axis overlaps a generic same-encoder token/quantization component, whereas the discordant D axis is not primarily token-boundary-driven or conventional mobility/exposure-driven by these descriptors; it may carry complementary modality information or unexplained representation noise.", ""]
    # standardized full coefficients
    dd2 = dd.copy(); zcols = struct + toks
    for c in zcols: dd2[c + "_s"] = (dd2[c] - dd2[c].mean()) / dd2[c].std(ddof=1)
    lines += ["### Standardized full-model coefficients (descriptive; token metrics collinear, individual coefficients not causal effects)", "", "| Predictor (per SD) | C_z beta [95% HC3 CI], p | D_z beta [95% HC3 CI], p |", "|---|---:|---:|"]
    summary["standardized_full_model"] = {}
    rC = smf.ols("C_z ~ " + " + ".join([c + "_s" for c in zcols]) + " + C(chain)", data=dd2).fit(cov_type="HC3")
    rD = smf.ols("D_z ~ " + " + ".join([c + "_s" for c in zcols]) + " + C(chain)", data=dd2).fit(cov_type="HC3")
    for c in zcols:
        k = c + "_s"; rec = {}
        for nm, r in [("C_z", rC), ("D_z", rD)]:
            ci = r.conf_int().loc[k]; rec[nm] = {"beta": float(r.params[k]), "ci95": [float(ci.iloc[0]), float(ci.iloc[1])], "p_HC3": float(r.pvalues[k])}
        summary["standardized_full_model"][c] = rec
        lines.append(f"| {c} | {rec['C_z']['beta']:+.3f} [{rec['C_z']['ci95'][0]:+.3f}, {rec['C_z']['ci95'][1]:+.3f}], p={rec['C_z']['p_HC3']:.4g} | {rec['D_z']['beta']:+.3f} [{rec['D_z']['ci95'][0]:+.3f}, {rec['D_z']['ci95'][1]:+.3f}], p={rec['D_z']['p_HC3']:.4g} |")
    lines += ["", "In the full model, L0 full-token divergence is the dominant token correlate of C (+0.412 SD per SD, CI +.279,+.545) and smaller/non-significant for D (+.109, CI −.022,+.241). D's largest conditional coefficients are Cα RMSF +0.321 and raw sidechain RMSF −0.336 (opposite signs; these correlated mobility covariates should not be over-interpreted causally): discordance leans ENS-high/SLAE-low at relatively higher backbone mobility with lower sidechain mobility, and vice versa. The low R²/LOPO for D cautions that these are weak conditional associations, not a predictive model.", ""]
    # verdict
    lines += ["## 5. What this adds to the nuance map (Tier 0 exploratory)", "", "1. **C and D are orthogonal coordinates.** Shared in-phase signal C has smaller variance (SD .824) than discordant contrast D (SD1.124). Agreement is not the opposite of disagreement; a residue can be high/low on either independently. Binary four-group labels are quadrants/tails of these continuous axes and should not be reified as biological classes.", "2. **The helix-rich ENS-only/coil-rich SLAE-only pattern is a tail phenomenon.** Continuous C/D are linearly neutral to secondary structure (Kruskal p≥.865; eta²≤.0003; H_occ ρ≤.033). This reinforces that ENS-only/SLAE-only are threshold-tail selections driven by correlated structural composition, not evidence that helix occupancy continuously shifts the shared or discordant residual.", "3. **C absorbs a generic token-boundary component; D is mostly token-independent.** Token instability predicts C moderately (token block R² .169, LOPO +.089; L0 divergence dominant) but D only weakly (R² .060, LOPO +.015; D–token correlations weak and not significant in full model). This qualifies the Tier 1 “shared” component: part of C’s variance is shared sensitivity of both residuals to ENSEMBITS discrete-token instability, especially RNase/2pu9; it is not purely physical convergence. The discordant D axis is the part less explained by token boundaries or conventional structure/mobility (combined R² .081, LOPO negative).", "4. **D is weakly aligned with a backbone-vs-sidechain mobility contrast** (raw Spearman with sidechain RMSF −.121; conditional full-model CA RMSF positive/sidechain RMSF negative) and negatively/positively mirrored in C's weak sidechain mobility +.101. Effects small; do not call mechanism. Plausibly D captures complementary modality differences (ENS continuous latent may be more responsive to backbone/Cα geometry, SLAE to mobile sidechain environments), or representation-specific noise; old data cannot decide.", "5. **Strategic reading:** the defensible shared signal C is moderate and partly token/quantization-coupled, not a pure physical phenotype; the most model-specific complementary information sits in D, which is orthogonal and not token-driven but also not strongly explained by old conventional observables. This is a more precise framing than “Agreement Tier1 + Disagreement mechanism”. Mechanism remains unproven; Tier 0 exploratory except the previously established Tier 1 measurement-level status of the underlying residual convergence, now qualified by its partial token overlap.", "", "Outputs: `continuous_scores_interpretation.json`, this Markdown summary, script `05-analysis/scripts/continuous_scores_nuance_audit.py`.", ""]
    (OUT / "continuous_scores_interpretation.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "continuous_scores_interpretation.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote continuous_scores_interpretation.json/.md")


if __name__ == "__main__":
    main()
