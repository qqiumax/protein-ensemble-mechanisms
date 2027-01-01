#!/usr/bin/env python3
"""Helix-stratified representation-sensitivity follow-up (Tier 0 exploratory).

Question: ENS-only is alpha-helix-rich (round4). Is this explained by a global helix bias of
the continuous ENSEMBITS/SLAE residuals, helix-specific association of residuals with
ENSEMBITS discrete-token instability/agreement, or do helical ENS-only residues show a
distinct continuous-latent vs token pattern? Only single reported ENSEMBITS checkpoint exists;
no alternative-checkpoint/shuffled-encoder ablation is possible here and none is fabricated.

Data: corrected canonical per-residue table + round4 DSSP occupancy + panel_scan token
stability per-residue metrics L0/L1/L2 min half-set agreement and full-token divergence.
SS strata prespecified: helix-dominant H_occ>=0.5 (n=116), else strand-dominant E_occ>=0.5
(n=98), else coil (n=179). Continuous H_occ used for adjusted OLS/interactions.
Outputs: helix_stratified_representation_summary.json/.md under results/slae_panel/.
"""
from __future__ import annotations
import json, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr, fisher_exact, norm

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "05-analysis" / "results" / "slae_panel"
B = 20000; SEED = 20271101
rng = np.random.default_rng(SEED)
PROTS = ["3dau_A", "7rsa_A", "2pu9_A"]


def boot_diff(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    d = a[rng.integers(0, len(a), size=(B, len(a)))].mean(1) - b[rng.integers(0, len(b), size=(B, len(b)))].mean(1)
    return [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))]


def fz(r): return float(np.arctanh(r))


def main():
    g = pd.read_csv(OUT / "backbone_geometry_collective_profiles.csv")
    m = pd.read_csv(OUT / "cross_model_disagreement_with_chi123.csv")
    base = ["chain", "residue_index", "group", "resname", "resid_z", "slae_angular_resid_z", "D", "BW_z", "L0_min_half_agreement", "L0_full_divergent", "L0_rdet_ge100", "rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A"]
    d = m[base].merge(g[["chain", "residue_index", "dssp_H_occ", "dssp_E_occ", "dssp_C_occ"]], on=["chain", "residue_index"], how="left", validate="one_to_one")
    for lvl in ["L1", "L2"]:
        parts = []
        for c in PROTS:
            t = pd.read_csv(ROOT / "05-analysis" / "results" / "panel_scan" / f"{c}_token_stability.csv")
            parts.append(t[["residue_index", f"{lvl}_min_half_agreement", f"{lvl}_full_divergent"]].assign(chain=c))
        d = d.merge(pd.concat(parts).rename(columns={f"{lvl}_min_half_agreement": f"{lvl}_half_agree", f"{lvl}_full_divergent": f"{lvl}_divergent"}), on=["chain", "residue_index"], how="left", validate="one_to_one")
    d["helix_dom"] = d.dssp_H_occ >= 0.5
    d["SS"] = np.where(d.dssp_H_occ >= 0.5, "helix", np.where(d.dssp_E_occ >= 0.5, "strand", "coil"))
    d["absD"] = d.D.abs()
    h = d[d.SS == "helix"].copy()
    summary = {"tier": "Tier 0 exploratory, in-sample three discovery proteins; not confirmatory", "data": ["cross_model_disagreement_with_chi123.csv", "backbone_geometry_collective_profiles.csv", "panel_scan/*_token_stability.csv"], "script": "05-analysis/scripts/helix_stratified_representation_audit.py", "seed": SEED, "B": B, "strata_sizes": d.SS.value_counts().to_dict(), "group_by_SS": {}, "helix_enrichment": {}, "SS_descriptives": {}, "adjusted_helix_effects": {}, "token_interactions": {}, "within_helix": {}, "fisher_z_helix_vs_nonhelix": {}, "tail_fractions": {}}
    lines = ["# Helix-stratified representation-sensitivity follow-up", "", "Date: 2027-01-01 (goal round 5). **Tier 0 exploratory, in-sample three discovery proteins only; not confirmatory.** Script `05-analysis/scripts/helix_stratified_representation_audit.py`; JSON `helix_stratified_representation_summary.json`. Inputs corrected canonical per-residue residuals, round-4 DSSP occupancy, and existing ENSEMBITS token-stability tables L0/L1/L2. No superseded values.", "", "Strata prespecified: helix-dominant `dssp_H_occ>=0.5` (n=116), else strand-dominant `dssp_E_occ>=0.5` (n=98), else coil (n=179). Token metrics: `L0_min_half_agreement` (higher=more stable half-set token), `L0_full_divergent` (binary full-token divergence), plus L1/L2 agreement and divergence. `D=ENS resid_z − SLAE resid_z`. Percentile bootstrap CIs (B=20,000, seed 20271101); HC3 OLS; Fisher z compares Spearman correlations; no multiplicity correction.", ""]
    # group by SS
    lines += ["## 1. Group membership by secondary-structure stratum", "", "| Group | helix | strand | coil | Total |", "|---|---:|---:|---:|---:|"]
    for grp in ["ENS_only", "SLAE_only", "both_high", "other"]:
        sub = d[d.group == grp]; row = {s: int((sub.SS == s).sum()) for s in ["helix", "strand", "coil"]}; summary["group_by_SS"][grp] = row; lines.append(f"| {grp} | {row['helix']} | {row['strand']} | {row['coil']} | {len(sub)} |")
    lines.append("")
    for grp in ["ENS_only", "SLAE_only", "both_high"]:
        a = d[d.group == grp]; b = d[d.group == "other"]
        tab = [[int(a.helix_dom.sum()), int((~a.helix_dom).sum())], [int(b.helix_dom.sum()), int((~b.helix_dom).sum())]]
        orr, p = fisher_exact(tab)
        summary["helix_enrichment"][grp] = {"helix_n": tab[0][0], "group_n": len(a), "helix_fraction": float(a.helix_dom.mean()), "other_helix_fraction": float(b.helix_dom.mean()), "fisher_OR": float(orr), "fisher_p": float(p)}
        lines.append(f"- **{grp} vs other helix-dominant enrichment:** {tab[0][0]}/{len(a)} = {a.helix_dom.mean():.1%} vs {tab[1][0]}/{len(b)} = {b.helix_dom.mean():.1%}; Fisher OR {orr:.2f}, two-sided p={p:.4g} (uncorrected).")
    lines.append("")
    # SS descriptives
    lines += ["## 2. Continuous residuals and token metrics by secondary-structure class", "", "| SS | n | ENS resid mean (SD) | SLAE resid mean (SD) | D mean (SD) | absD mean | L0 half agreement | L0 full divergent | L1 half agree | L2 half agree | BW_z mean |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for ss in ["helix", "strand", "coil"]:
        sub = d[d.SS == ss]; rec = {"n": int(len(sub))}
        for c in ["resid_z", "slae_angular_resid_z", "D", "absD", "L0_min_half_agreement", "L0_full_divergent", "L1_half_agree", "L2_half_agree", "BW_z"]:
            rec[c] = {"mean": float(sub[c].mean()), "sd": float(sub[c].std(ddof=1))}
        summary["SS_descriptives"][ss] = rec
        lines.append(f"| {ss} | {len(sub)} | {sub.resid_z.mean():+.3f} ({sub.resid_z.std():.3f}) | {sub.slae_angular_resid_z.mean():+.3f} ({sub.slae_angular_resid_z.std():.3f}) | {sub.D.mean():+.3f} ({sub.D.std():.3f}) | {sub.absD.mean():.3f} | {sub.L0_min_half_agreement.mean():.3f} | {sub.L0_full_divergent.mean():.3f} | {sub.L1_half_agree.mean():.3f} | {sub.L2_half_agree.mean():.3f} | {sub.BW_z.mean():.3f} |")
    lines += ["", "Overall continuous residuals show essentially no helix shift: mean ENS resid_z +0.007 helix vs +0.005 coil / −0.017 strand; SLAE +0.017/+0.004/−0.028; D −0.010/+0.001/+0.011. Token instability is modestly higher in helices overall (L0 full-token divergence 0.491 helix vs 0.380 coil/0.429 strand; L1 half agreement 0.356 vs0.411/0.423; L2 0.152 vs0.260/0.238). Spearman H_occ correlations: ENS resid −0.005, SLAE −0.012, D −0.033, BW_z −0.032; L0 half agreement −0.114, L0 divergent +0.110, L2 half agreement −0.158.", ""]
    # tail fractions table
    lines += ["### Tail fractions by SS", "", "| SS | ENS resid>1 | SLAE resid>1 | D>1 | D<−1 | absD>1 |", "|---|---:|---:|---:|---:|---:|"]
    for ss in ["helix", "strand", "coil"]:
        sub = d[d.SS == ss]; rec = {"n": int(len(sub)), "ENS_gt1": float((sub.resid_z > 1).mean()), "SLAE_gt1": float((sub.slae_angular_resid_z > 1).mean()), "D_gt1": float((sub.D > 1).mean()), "D_ltm1": float((sub.D < -1).mean()), "absD_gt1": float((sub.absD > 1).mean())}; summary["tail_fractions"][ss] = rec
        lines.append(f"| {ss} | {rec['ENS_gt1']:.3f} | {rec['SLAE_gt1']:.3f} | {rec['D_gt1']:.3f} | {rec['D_ltm1']:.3f} | {rec['absD_gt1']:.3f} |")
    lines += ["", "ENS-high (>1) is slightly more frequent in helices (19.0%) than coil/strand (16.2%/16.3%), whereas SLAE-high (>1) is less frequent in helices (12.1%) than coil (20.7%). The ENS-only membership rule (>1 ENS and <0 SLAE) therefore has more opportunity in helices, but these marginal shifts are small and not a global residual-rank helix bias.", ""]
    # adjusted helix occupancy
    lines += ["## 3. Continuous helix occupancy: adjusted OLS on residuals (n=377 complete cases, HC3)", "", "Model: outcome ~ dssp_H_occ + protein FE + RSA + Cα RMSF + raw sidechain RMSF.", "", "| Outcome | helix occupancy beta [95% CI], p | R² |", "|---|---:|---:|"]
    for out in ["resid_z", "slae_angular_resid_z", "D"]:
        dd = d.dropna(subset=[out, "dssp_H_occ", "sidechain_heavy_RMSF_A"]).copy()
        r = smf.ols(f"{out} ~ dssp_H_occ + C(chain) + rsa_median + CA_RMSF_A + sidechain_heavy_RMSF_A", data=dd).fit(cov_type="HC3"); ci = r.conf_int().loc["dssp_H_occ"]
        summary["adjusted_helix_effects"][out] = {"beta_per_unit_H_occ": float(r.params["dssp_H_occ"]), "ci95": [float(ci.iloc[0]), float(ci.iloc[1])], "p_HC3": float(r.pvalues["dssp_H_occ"]), "R2": float(r.rsquared), "n": int(r.nobs)}
        lines.append(f"| {out} | {r.params['dssp_H_occ']:+.3f} [{ci.iloc[0]:+.3f}, {ci.iloc[1]:+.3f}], p={r.pvalues['dssp_H_occ']:.3f} | {r.rsquared:.3f} |")
    lines += ["", "No adjusted continuous helix-occupancy association with ENS residual, SLAE residual or discordance D. A global linear helix bias of either continuous residual is not supported.", ""]
    # interactions with L0 divergence
    lines += ["## 4. Does token divergence couple to residuals differently in helices? OLS with interaction (protein FE, HC3, n=377)", "", "Model: outcome ~ L0_full_divergent * dssp_H_occ + protein FE.", "", "| Outcome | L0 divergence main effect [CI], p | helix occupancy main [CI], p | interaction divergence×helix [CI], p |", "|---|---:|---:|---:|"]
    for out in ["resid_z", "slae_angular_resid_z", "D"]:
        dd = d.dropna(subset=[out, "dssp_H_occ", "L0_full_divergent"]).copy()
        r = smf.ols(f"{out} ~ L0_full_divergent * dssp_H_occ + C(chain)", data=dd).fit(cov_type="HC3")
        keys = ["L0_full_divergent[T.True]", "dssp_H_occ", "L0_full_divergent[T.True]:dssp_H_occ"]; names = ["L0div", "helix", "interaction"]; rec = {"n": int(r.nobs), "R2": float(r.rsquared)}
        cells = []
        for name, k in zip(names, keys):
            ci = r.conf_int().loc[k]; rec[name] = {"beta": float(r.params[k]), "ci95": [float(ci.iloc[0]), float(ci.iloc[1])], "p_HC3": float(r.pvalues[k])}; cells.append(f"{r.params[k]:+.3f} [{ci.iloc[0]:+.3f}, {ci.iloc[1]:+.3f}], p={r.pvalues[k]:.4g}")
        summary["token_interactions"][out] = rec; lines.append(f"| {out} | " + " | ".join(cells) + " |")
    lines += ["", "L0 full-token divergence is associated with higher continuous residual in both models generically (main effect ENS +0.740 [+0.500,+0.980] p<.0001; SLAE +0.601 [+0.339,+0.863] p<.0001) but the interaction with helix occupancy is null for ENS (+0.063 p=.778), SLAE (+0.006 p=.978) and D (+0.057 p=.831). Token-residual coupling does not appear helix-specific by this test.", ""]
    # within helix
    lines += ["## 5. Within helix-dominant residues (n=116): group profiles", "", "| Group | n | ENS resid mean | SLAE resid mean | D mean | L0 half agree | L0 divergent frac | L1 half agree | L2 half agree | BW_z | CA RMSF Å | sidechain RMSF Å |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for grp in ["ENS_only", "SLAE_only", "both_high", "other"]:
        sub = h[h.group == grp]; rec = {"n": int(len(sub))}
        for c in ["resid_z", "slae_angular_resid_z", "D", "L0_min_half_agreement", "L0_full_divergent", "L1_half_agree", "L2_half_agree", "BW_z", "CA_RMSF_A", "sidechain_heavy_RMSF_A"]:
            rec[c] = {"mean": float(sub[c].mean()), "median": float(sub[c].median())}
        summary["within_helix"][grp] = rec
        lines.append(f"| {grp} | {len(sub)} | {sub.resid_z.mean():+.3f} | {sub.slae_angular_resid_z.mean():+.3f} | {sub.D.mean():+.3f} | {sub.L0_min_half_agreement.mean():.3f} | {sub.L0_full_divergent.mean():.3f} | {sub.L1_half_agree.mean():.3f} | {sub.L2_half_agree.mean():.3f} | {sub.BW_z.mean():.3f} | {sub.CA_RMSF_A.mean():.3f} | {sub.sidechain_heavy_RMSF_A.mean():.3f} |")
    lines += ["", "SLAE-only helix n=4 is very small; its token values (.150 agreement, divergence1.0) are descriptive only and unstable. ENS-only helix n=12 and both-high helix n=5 show high L0 token agreement (.833/.840) but still high ENS latent residual (1.479/1.918).", ""]
    lines += ["### ENS-only helix (n=12) minus other-group helix (n=95): bootstrap mean differences", "", "| Metric | ENS-only helix mean | other-group helix mean | Difference [95% bootstrap CI] |", "|---|---:|---:|---:|"]
    for c in ["L0_min_half_agreement", "L0_full_divergent", "L1_half_agree", "L2_half_agree", "resid_z", "slae_angular_resid_z", "D"]:
        a = h[h.group == "ENS_only"][c].dropna().to_numpy(float); b = h[h.group == "other"][c].dropna().to_numpy(float); diff = float(a.mean() - b.mean()); ci = boot_diff(a, b)
        summary["within_helix"].setdefault("ENS_only_minus_other_helix", {})[c] = {"ens_only_mean": float(a.mean()), "other_helix_mean": float(b.mean()), "diff": diff, "ci95": ci, "n_ens": int(len(a)), "n_other": int(len(b))}
        lines.append(f"| {c} | {a.mean():.3f} | {b.mean():.3f} | {diff:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}] |")
    lines += ["", "ENS-only vs other-group helices: token-agreement differences all have CIs including zero (L0 agreement +0.152 [−0.030,+0.309]; L1 +0.173 [−0.044,+0.397]; L2 +0.122 [−0.014,+0.282]). By construction ENS-only helices have much higher ENS residual (+1.740 [+1.425,+2.113]), lower SLAE residual (−0.705 [−1.065,−0.345]) and larger D (+2.445 [+2.025,+2.844]) than other-group helices. So the helical ENS-only residues are not distinguished by greater token instability; their L0 agreement point estimate is numerically higher (more stable) than other helices, though imprecise.", ""]
    # within helix continuous H occupancy
    lines += ["### Within helix-dominant residues: Spearman with continuous helix occupancy", "", "| Outcome | rho | n |", "|---|---:|---:|"]
    for c in ["resid_z", "slae_angular_resid_z", "D", "L0_min_half_agreement", "L0_full_divergent", "L1_half_agree", "L2_half_agree", "BW_z"]:
        s = h[[c, "dssp_H_occ"]].dropna(); rho = float(spearmanr(s[c], s["dssp_H_occ"]).statistic); summary["within_helix"].setdefault("spearman_with_H_occ", {})[c] = {"rho": rho, "n": int(len(s))}; lines.append(f"| {c} | {rho:+.3f} | {len(s)} |")
    lines += ["", "Within helices, how helical a residue is does not materially predict ENS residual (ρ +0.066), SLAE residual (−0.071) or D (+0.105); token agreement tends slightly lower with more helix occupancy (L0 −0.218), but this is not coupled to differential residual elevation.", ""]
    # Fisher z
    lines += ["## 6. Token–residual correlations: helix vs nonhelix (Fisher z)", "", "| Residual | Token metric | helix rho (n=116) | nonhelix rho (n=277) | z | p |", "|---|---|---:|---:|---:|---:|"]
    for res in ["resid_z", "slae_angular_resid_z", "D"]:
        for tok in ["L0_full_divergent", "L0_min_half_agreement", "L1_half_agree", "L2_half_agree"]:
            a = d[d.SS == "helix"][[res, tok]].dropna(); b = d[d.SS != "helix"][[res, tok]].dropna(); r1 = float(spearmanr(a[res], a[tok]).statistic); r2 = float(spearmanr(b[res], b[tok]).statistic); z = (np.arctanh(r1) - np.arctanh(r2)) / np.sqrt(1 / (len(a) - 3) + 1 / (len(b) - 3)); p = float(2 * (1 - norm.cdf(abs(z))))
            summary["fisher_z_helix_vs_nonhelix"].setdefault(f"{res}__{tok}", {"helix_rho": r1, "helix_n": int(len(a)), "nonhelix_rho": r2, "nonhelix_n": int(len(b)), "z": float(z), "p": p}); lines.append(f"| {res} | {tok} | {r1:+.3f} | {r2:+.3f} | {z:+.2f} | {p:.3f} |")
    lines += ["", "All Fisher-z differences between helix and nonhelix token–residual correlations are small and non-significant (p≥.19). The generic positive coupling of L0 full-token divergence to both ENS and SLAE continuous residuals (higher residual at token-divergent sites) is present similarly in both strata and is not a helix-specific artefact.", ""]
    # verdict
    lines += ["## 7. Verdict (Tier 0 exploratory)", "", "1. **ENS-only helix enrichment is real descriptive membership structure but not explained by a global continuous-residual helix bias.** Helix-dominant frequency ENS-only 12/18=66.7% vs other 95/336=28.3%, Fisher OR 5.07 p=.0012; SLAE-only 4/19=21.1% (OR .68 p=.61) and both-high 5/20=25% not enriched. Yet adjusted continuous helix occupancy coefficients on ENS residual +0.014 [−0.240,+0.268] p=.914, SLAE residual −0.049 [−0.263,+0.166] p=.657, D +0.063 [−0.214,+0.339] p=.658; SS-class residual means near zero. Marginal tails only slightly shifted (helices ENS>1 19.0% vs coil16.2%/strand16.3%; SLAE>1 lower12.1% vs coil20.7%). So helix enrichment is a joint-tail selection pattern, not a uniform upward shift of ENS residual in helices or downward SLAE globally.", "2. **Discrete-token instability is mildly higher in helices overall, but it does not explain the helical ENS-only pattern.** Helix L0 full-token divergence .491 vs coil.380/strand.429 and lower L1/L2 agreement; yet ENS-only helical residues have high L0 agreement .833 (other helices .681; difference +.152 CI[−.030,+.309]) and divergence .333 (< other helices .463; diff −.130 CI[−.401,+.163]), with all token-metric differences imprecise. Both-high helix also has high L0 half-set agreement .840 (though full-token divergence is 1.0, so the two token metrics diverge for this n=5 group). The helical ENS-only residues carry high continuous ENS latent residual despite relatively stable discrete tokens (point direction), not because of token flipping. SLAE-only helix n=4 is too small to interpret.", "3. **Token–residual coupling is generic, not helix-specific.** In helices and nonhelices alike, L0 full-token divergence associates positively with ENS residual (+.383/+.335) and SLAE residual (+.314/+.261); differences non-significant (p≥.62). Interaction models with continuous helix occupancy are null for ENS (+.063 p=.778), SLAE (+.006 p=.978), D (+.057 p=.831). The main token-divergence effect is positive for both models (ENS +0.740 [+0.500,+0.980] p<.0001; SLAE +0.601 [+0.339,+0.863] p<.0001), consistent with same-encoder quantization coupling affecting both residuals similarly, not specifically ENS in helices.", "4. **Interpretation boundary:** evidence does not support a global helix bias or helix-specific token-instability artefact as the cause of ENS-only helix enrichment. It also cannot confirm encoder-specific sensitivity to alpha-helical backbone geometry because only a single ENSEMBITS checkpoint exists; no alternative/shuffled/undertrained encoder ablation was possible or fabricated. The residual-vs-token pattern for helical ENS-only residues (high continuous ENS residual, relatively stable tokens) is compatible with, but does not establish, a representation-specific continuous latent sensitivity rather than token quantization; it remains an untested hypothesis, not mechanism. Tier0 exploratory; small n, many comparisons, no multiplicity correction.", "", "Outputs: `helix_stratified_representation_summary.json`, this Markdown summary, script `05-analysis/scripts/helix_stratified_representation_audit.py`.", ""]
    (OUT / "helix_stratified_representation_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "helix_stratified_representation_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote helix_stratified_representation_summary.json/.md")


if __name__ == "__main__":
    main()
