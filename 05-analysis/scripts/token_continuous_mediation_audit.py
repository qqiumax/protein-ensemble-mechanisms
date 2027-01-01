#!/usr/bin/env python3
"""Old-data nuance follow-up: is the token coupling of shared C an independent quantization-boundary effect, or mostly a discrete shadow of raw continuous ENSEMBITS latent divergence?

Tier 0 explanatory, corrected canonical old data only, in-sample three discovery proteins.
Raw continuous latent divergence BW_z and discrete token stability come from the same ENSEMBITS
encoder; E is the continuous-latent residual built from BW_z, A is SLAE angular residual.
No new experiments/external data. Outputs token_continuous_mediation.md/.json.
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
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]


def lopo_r2(df, out, cols):
    X = pd.get_dummies(df[["chain"] + cols], columns=["chain"], drop_first=True, dtype=float).to_numpy()
    y = df[out].to_numpy(); pred = np.empty(len(df))
    for tr, te in LeaveOneGroupOut().split(X, y, df.chain):
        pred[te] = LinearRegression().fit(X[tr], y[tr]).predict(X[te])
    return float(r2_score(y, pred))


def main():
    m = pd.read_csv(OUT / "cross_model_disagreement_with_chi123.csv")
    for lvl in ["L1", "L2"]:
        parts = []
        for c in PROTS:
            t = pd.read_csv(ROOT / "05-analysis" / "results" / "panel_scan" / f"{c}_token_stability.csv")
            parts.append(t[["residue_index", f"{lvl}_min_half_agreement", f"{lvl}_full_divergent"]].assign(chain=c))
        m = m.merge(pd.concat(parts).rename(columns={f"{lvl}_min_half_agreement": f"{lvl}_agree", f"{lvl}_full_divergent": f"{lvl}_div"}), on=["chain", "residue_index"], how="left", validate="one_to_one")
    m["Cstd"] = (m.resid_z + m.slae_angular_resid_z) / 2.0
    m["Dstd"] = m.resid_z - m.slae_angular_resid_z
    for c in ["Cstd", "Dstd"]:
        m[c + "_z"] = (m[c] - m[c].mean()) / m[c].std(ddof=1)
    for a, b in [("L0_full_divergent", "L0divf"), ("L1_div", "L1divf"), ("L2_div", "L2divf")]:
        m[b] = m[a].astype(float)
    toks = ["L0_min_half_agreement", "L1_agree", "L2_agree", "L0divf", "L1divf", "L2divf"]
    summary = {"tier": "Tier 0 explanatory old-data follow-up; in-sample three discovery proteins; no new experiments/external data", "data": ["cross_model_disagreement_with_chi123.csv", "panel_scan/*_token_stability.csv"], "script": "05-analysis/scripts/token_continuous_mediation_audit.py", "n": int(len(m)), "correlations": {}, "models": {}, "within_protein_adjusted_R2_increment": {}}
    lines = ["# Is C's token coupling an independent quantization-boundary effect, or mostly a shadow of raw continuous ENSEMBITS latent divergence?", "", "Date: 2027-01-01 (goal round 10 old-data nuance follow-up; no new experiments/external data). **Tier 0 explanatory, in-sample three discovery proteins.** Script `05-analysis/scripts/token_continuous_mediation_audit.py`; JSON `token_continuous_mediation.json`. Corrected canonical residuals + raw continuous latent divergence `BW_z` + existing L0/L1/L2 token stability. E=`resid_z`, A=`slae_angular_resid_z`, C=(E+A)/2 standardized `Cstd_z`, D=E−A standardized `Dstd_z`. `BW_z` and discrete tokens derive from the same ENSEMBITS encoder; E was built from continuous `BW_z` residualized on conventional covariates. Tier 0; associations are not causal proof of direction.", ""]
    lines += ["## 1. Discrete-token instability tracks raw continuous latent divergence, especially in RNase A / 2pu9", "", "| Variable | Spearman with L0 full-token divergence (all n=393) |", "|---|---:|"]
    for c in ["BW_z", "resid_z", "slae_angular_resid_z", "Cstd", "Dstd", "L1divf", "L2divf", "L0_min_half_agreement", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "rsa_median"]:
        s = m[["L0_full_divergent", c]].dropna(); rho = float(spearmanr(s.iloc[:, 0], s.iloc[:, 1]).statistic); summary["correlations"][c] = rho; lines.append(f"| {c} | {rho:+.3f} |")
    lines += ["", "L0 full-token divergence correlates with raw continuous ENSEMBITS divergence BW_z at ρ=+.443 overall; with ENS residual E +.348, SLAE residual A +.272, shared C +.371, discordant D +.088. Against raw local mobility/exposure, L0 divergence is nearly unrelated (CA RMSF +.101, raw sidechain RMSF +.053, RSA −.095). Token divergence is therefore not merely a proxy for conventional local flexibility; it behaves like a discrete readout/shadow of continuous latent dispersion from the same encoder.", "", "| Protein | L0div vs BW_z | L0div vs E | L0div vs A | L0div vs C | L0div vs D |", "|---|---:|---:|---:|---:|---:|"]
    for chain in PROTS:
        g = m[m.chain == chain]; rec = {}; vals = []
        for c in ["BW_z", "resid_z", "slae_angular_resid_z", "Cstd", "Dstd"]:
            r = float(spearmanr(g.L0_full_divergent, g[c]).statistic); rec[c] = r; vals.append(f"{r:+.3f}")
        summary.setdefault("per_protein_L0div_spearman", {})[chain] = rec; lines.append(f"| {chain} | " + " | ".join(vals) + " |")
    lines += ["", "The protein pattern of token coupling mirrors raw continuous latency: RNase A and 2pu9 show strong L0div–BW_z associations (+.609/+.429) and stronger C–token coupling; DHFR is weak on both (+.137 BW_z; C–L0div +.182). This suggests the apparent token coupling of shared C is largely the same continuous-dispersion variation expressed discretely, particularly in RNase/2pu9, rather than a separate quantization-only contamination unique to C.", ""]
    # models
    outs = ["resid_z", "slae_angular_resid_z", "Cstd_z", "Dstd_z"]
    lines += ["## 2. Does the token block add explanatory variance beyond raw continuous BW_z?", "", "OLS with protein fixed effects; outcomes E/A on original standardized-residual scale, C/D standardized. In-sample R²/adjusted R², LOPO = leave-one-protein-out CV R². Token block = L0/L1/L2 half-set agreement + L0/L1/L2 divergence indicators.", "", "| Outcome | Predictors | in-sample R² | adjusted R² | LOPO R² |", "|---|---|---:|---:|---:|"]
    for out in outs:
        dd = m.dropna(subset=toks + [out, "BW_z"]).copy(); summary["models"][out] = {}
        for name, cols_b in [("protein FE only", []), ("raw continuous BW_z", ["BW_z"]), ("token block only", toks), ("BW_z + token block", ["BW_z"] + toks)]:
            form = out + " ~ " + (" + ".join(cols_b) + " + " if cols_b else "") + "C(chain)"; r = smf.ols(form, data=dd).fit(cov_type="HC3"); lr = lopo_r2(dd, out, cols_b)
            summary["models"][out][name] = {"in_sample_R2": float(r.rsquared), "adjusted_R2": float(r.rsquared_adj), "LOPO_R2": lr}; lines.append(f"| {out} | {name} | {r.rsquared:.3f} | {r.rsquared_adj:.3f} | {lr:+.3f} |")
    lines += ["", "Raw continuous BW_z alone explains most residual variance it can see: E R² .643 (LOPO +.295), C .470 (LOPO +.211), D .175 (LOPO +.081), A .109 (LOPO +.045). Token block alone explains less (E .187, C .178, A .089, D .053; LOPO +.117/+.108/+.033/+.005). Adding tokens on top of BW_z raises in-sample R² only ~.02–.04 (E .643→.662; A .109→.150; C .470→.499; D .175→.207); LOPO changes are E +.295→+.309, A +.045→+.033 (worse), C +.211→+.206 (no gain), D +.081→+.095 (+.014). The token block thus provides small/no cross-protein generalization beyond continuous dispersion; most of what token metrics know about C is already in raw continuous ENSEMBITS latency.", ""]
    # standardized coefficients full
    lines += ["### Standardized full-model coefficients (BW_z + token block, protein FE, n=393; descriptive, token metrics collinear)", "", "| Predictor (per SD) | E (ENS resid) | A (SLAE resid) | C shared | D discordant |", "|---|---:|---:|---:|---:|"]
    summary["standardized_full_coefficients"] = {}
    z = ["BW_z"] + toks; dd = m.dropna(subset=z + outs).copy()
    for c in z: dd[c + "_s"] = (dd[c] - dd[c].mean()) / dd[c].std(ddof=1)
    models = {out: smf.ols(out + " ~ " + " + ".join([c + "_s" for c in z]) + " + C(chain)", data=dd).fit(cov_type="HC3") for out in outs}
    for c in z:
        k = c + "_s"; cells = []
        for out in outs:
            r = models[out]; ci = r.conf_int().loc[k]; rec = {"beta": float(r.params[k]), "ci95": [float(ci.iloc[0]), float(ci.iloc[1])], "p_HC3": float(r.pvalues[k])}; summary["standardized_full_coefficients"].setdefault(c, {})[out] = rec
            cells.append(f"{rec['beta']:+.3f} [{rec['ci95'][0]:+.3f},{rec['ci95'][1]:+.3f}], p={rec['p_HC3']:.3g}")
        lines.append(f"| {c} | " + " | ".join(cells) + " |")
    lines += ["", "After controlling raw continuous BW_z: E's token coefficients largely vanish (L0 divergence +.042 p=.312; only L2 divergence +.144 p=.0014 remains small); A retains a residual L0-divergence coefficient +.176 p=.0051; C shared retains +.132 p=.0054; D token coefficients have inconsistent signs (L0div −.119 p=.065, L2div +.150 p=.025) and no coherent boundary direction. Raw BW_z is the dominant standardized predictor for E (+.879), C (+.725), D (+.502), and positive for A (+.316).", ""]
    # within-protein increment
    lines += ["## 3. Within-protein: where does token information add beyond BW_z?", "", "Adjusted R² difference (token block added to BW_z, same protein only). Positive = token metrics carry some extra in-protein variance beyond raw continuous BW_z.", "", "| Protein | E ΔadjR² | A ΔadjR² | C ΔadjR² | D ΔadjR² |", "|---|---:|---:|---:|---:|"]
    for chain in PROTS:
        g = m[m.chain == chain].dropna(subset=toks + outs + ["BW_z"]).copy(); vals = []
        for out in outs:
            r1 = smf.ols(out + " ~ BW_z", data=g).fit(); r2 = smf.ols(out + " ~ BW_z + " + " + ".join(toks), data=g).fit(); dlt = float(r2.rsquared_adj - r1.rsquared_adj); summary["within_protein_adjusted_R2_increment"].setdefault(chain, {})[out] = dlt; vals.append(f"{dlt:+.3f}")
        lines.append(f"| {chain} | " + " | ".join(vals) + " |")
    lines += ["", "For E, token metrics add essentially nothing within any protein (DHFR −.000, RNase +.014, 2pu9 +.004). For A and C, small positive token increments occur only in RNase A (+.057 A / +.042 C) and 2pu9 (+.073 A / +.046 C); DHFR increments are zero/negative (A −.016/C −.009). This localizes the residual token-boundary component to RNase A/2pu9 SLAE/shared residual and explains why token adjustment attenuates their E–A convergence more than DHFR's. It is small relative to total variance and could reflect either genuine additional tokenization-sensitive signal or same-encoder noise; old data cannot decide causality.", ""]
    lines += ["## 4. Refined verdict / update to N8", "", "1. **The earlier statement “shared C is partly generic same-encoder token/quantization-coupled” needs a mechanistic refinement:** token divergence is itself strongly tied to raw continuous ENSEMBITS latent dispersion (L0div–BW_z ρ+.443; RNase +.609,2pu9 +.429,DHFR +.137). Most of the token–C association is therefore **consistent with being a discrete shadow of the same continuous latent divergence** that already defines E, not clear evidence of an extra independent quantization artifact. On top of raw BW_z, the whole token block adds only ~2–4% in-sample R² and negligible/negative LOPO generalization for A and C; within protein, residual token increments are small and confined to RNase/2pu9.", "2. **This does not make C a pure physical signal.** BW_z, E and discrete tokens all come from the same ENSEMBITS encoder; E is constructed from continuous BW_z. Their overlap cannot serve as independent physical validation. What it does meaningfully say: token instability is not an unrelated contaminant layer; it largely indexes continuous latent dispersion magnitude. The shared C–SLAE convergence likely reflects some ENS continuous latent heterogeneity that SLAE angular residual also partially tracks (A–BW_z ρ+.254), with token metrics being an imperfect discrete readout of that heterogeneity. True physical origin remains open.", "3. **D remains the relatively token-independent model-discordance axis.** Raw token coupling with D is weak (L0div ρ+.088) and tokens add only ~.014 LOPO beyond BW_z; no coherent token direction in full coefficients. Its partial link to raw BW_z (R² .175; standardized +.502) is expected because D=E−A and E is driven by BW_z. D's remaining variance is not explained by tokens or conventional structure; physical modality vs representation noise unresolved.", "4. **Protein-specific story strengthened:** RNase A and 2pu9 have strong L0div–BW_z coupling and small residual token/SLAE increments; DHFR token metrics add nothing beyond raw continuous latency. The three-protein “Agreement” should be interpreted as a moderate shared measurement-level signal with protein-specific mixture of continuous latent dispersion and a smaller residual tokenization-sensitive component in RNase/2pu9, not three identical mechanisms. Tier 0 explanatory; no new experiments/downloads; no mechanism upgrade.", "", "Outputs: `token_continuous_mediation.json`, this Markdown summary, script `05-analysis/scripts/token_continuous_mediation_audit.py`.", ""]
    (OUT / "token_continuous_mediation.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "token_continuous_mediation.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote token_continuous_mediation.json/.md")


if __name__ == "__main__":
    main()
