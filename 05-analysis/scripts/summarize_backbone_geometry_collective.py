#!/usr/bin/env python3
"""Summarize DSSP secondary-structure occupancy and collective Cα PCA metrics; test whether ENS-only backbone H-bond lead is SS-confounded.

Tier 0 exploratory, in-sample three discovery proteins. Reads corrected canonical groups,
round3 raw contact profiles, and round4 backbone geometry profiles. Descriptive only; no
multiplicity correction; matching with replacement.
"""
from __future__ import annotations
import json, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "05-analysis" / "results" / "slae_panel"
B = 20000; SEED = 20271101
rng = np.random.default_rng(SEED)
GROUPS = ["other", "ENS_only", "SLAE_only", "both_high"]
METRICS = ["dssp_H_occ", "dssp_E_occ", "dssp_C_occ", "ca_pca_top10_var_fraction", "ca_pca_top10_rms_A", "ca_pca_top1_var_fraction", "ca_total_var_A2"]
PRIMARY = ["dssp_H_occ", "dssp_E_occ", "dssp_C_occ", "ca_pca_top10_var_fraction", "ca_pca_top10_rms_A", "ca_pca_top1_var_fraction"]


def boot_diff(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    d = a[rng.integers(0, len(a), size=(B, len(a)))].mean(1) - b[rng.integers(0, len(b), size=(B, len(b)))].mean(1)
    return [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))]


def perm_within(d, grp, out):
    dd = d[d.group.isin([grp, "other"])].dropna(subset=[out]).copy()
    obs = float(dd.loc[dd.group == grp, out].mean() - dd.loc[dd.group == "other", out].mean())
    counts = dd[dd.group == grp].groupby("chain").size().to_dict()
    chains = [(g[out].to_numpy(float), int(counts.get(c, 0))) for c, g in dd.groupby("chain")]
    ps = np.empty(B)
    for b in range(B):
        sg = []; so = []
        for vals, n in chains:
            ii = rng.permutation(len(vals)); sg.append(vals[ii[:n]]); so.append(vals[ii[n:]])
        ps[b] = np.concatenate(sg).mean() - np.concatenate(so).mean()
    return float((1 + np.sum(np.abs(ps) >= abs(obs))) / (B + 1))


def nn_match(d, grp, out, covs):
    t = d[(d.group == grp) & d[out].notna()].copy(); pool = d[(d.group == "other") & d[out].notna()].copy()
    sd = {c: float(pool[c].astype(float).std(ddof=1)) or 1.0 for c in covs}
    rows = []
    for _, tr in t.iterrows():
        cand = pool[(pool.chain == tr.chain) & (pool.resname == tr.resname)].dropna(subset=list(covs))
        if len(cand) == 0:
            continue
        dist = sum(((cand[c].astype(float) - tr[c]) / sd[c]).to_numpy() ** 2 for c in covs)
        ctrl = cand.iloc[int(np.argmin(dist))]
        rows.append({"chain": tr.chain, "target": float(tr[out]), "control": float(ctrl[out]), "diff": float(tr[out] - ctrl[out])})
    r = pd.DataFrame(rows); diffs = r["diff"].to_numpy(float); bs = diffs[rng.integers(0, len(diffs), size=(B, len(diffs)))].mean(1)
    return {"n_matched": int(len(r)), "mean_paired_diff": float(diffs.mean()), "bootstrap_ci95": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))], "positive_pairs": int((diffs > 0).sum()), "per_protein_mean_diff": r.groupby("chain")["diff"].mean().to_dict()}


def main():
    geom = pd.read_csv(OUT / "backbone_geometry_collective_profiles.csv")
    hb = pd.read_csv(OUT / "hbond_contact_group_profiles.csv")[["chain", "residue_index", "bb_degree_total_mean"]]
    m = pd.read_csv(OUT / "cross_model_disagreement_with_chi123.csv")[["chain", "residue_index", "group", "resname", "rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "resid_z", "slae_angular_resid_z"]]
    d = m.merge(geom.drop(columns=["resname"]), on=["chain", "residue_index"], how="left", validate="one_to_one").merge(hb, on=["chain", "residue_index"], how="left")
    d["group"] = pd.Categorical(d.group, categories=GROUPS)
    prov = json.loads((OUT / "backbone_geometry_collective_profiles.provenance.json").read_text(encoding="utf-8"))
    summary = {"tier": "Tier 0 exploratory, in-sample three discovery proteins; descriptive only", "data": ["backbone_geometry_collective_profiles.csv", "hbond_contact_group_profiles.csv", "cross_model_disagreement_with_chi123.csv"], "script": "05-analysis/scripts/summarize_backbone_geometry_collective.py", "seed": SEED, "B": B, "global_pca": prov["global_pca"], "dssp_group_means": {}, "collective": {}, "hbond_lead_ss_adjustment": {}, "correlations": {}, "matched_collective": {}}
    lines = ["# Higher-order backbone geometry audit: DSSP occupancy, collective Cα modes, and re-test of the ENS-only backbone H-bond lead", "", "Date: 2027-01-01 (goal round 4). **Tier 0 exploratory, in-sample three discovery proteins; not confirmatory.** Raw geometry scripts `audit_backbone_geometry_collective.py` -> `backbone_geometry_collective_profiles.csv`/`.provenance.json`, `dssp_secondary_structure_occupancy.csv`; summary `summarize_backbone_geometry_collective.py` -> this file + `backbone_geometry_collective_summary.json`. All inputs corrected canonical; no superseded values.", "", "Definitions: DSSP from mdtraj.compute_dssp(simplified=True) on each replica P100, class fractions averaged over R1–R3 (H helix, E strand, C coil/turn). Collective Cα modes: P100 R1–R3 pooled 300 frames per protein, Cα Cartesian coordinates (Å) globally mean-centred, SVD; top10 variance contribution per residue / total residue variance = `ca_pca_top10_var_fraction`; sqrt(top10 contribution)=`ca_pca_top10_rms_A`; top1 analogous. Global top10 share of total coordinate variance: DHFR {:.3f}, RNase {:.3f}, 2pu9 {:.3f}.".format(prov["global_pca"]["3dau_A"]["top10_fraction_of_total_coordinate_variance"], prov["global_pca"]["7rsa_A"]["top10_fraction_of_total_coordinate_variance"], prov["global_pca"]["2pu9_A"]["top10_fraction_of_total_coordinate_variance"]), ""]
    lines += ["## 1. Secondary-structure composition differs strongly by group", "", "| DSSP occupancy | ENS-only mean (n=18) | SLAE-only mean (n=19) | both-high mean (n=20) | other mean (n=336) |", "|---|---:|---:|---:|---:|"]
    for k in ["dssp_H_occ", "dssp_E_occ", "dssp_C_occ"]:
        rec = {}
        for g in GROUPS:
            v = d.loc[d.group == g, k].dropna().to_numpy(float); rec[g] = {"n": int(len(v)), "mean": float(v.mean()), "median": float(np.median(v))}
        summary["dssp_group_means"][k] = rec
        b = rec
        lines.append(f"| {k} | {b['ENS_only']['mean']:.3f} | {b['SLAE_only']['mean']:.3f} | {b['both_high']['mean']:.3f} | {b['other']['mean']:.3f} |")
    lines += ["", "ENS-only is alpha-helix-rich (65.2% helix frames vs 28.3% other; median occupancy 0.952), SLAE-only and both-high are coil-rich (56.5% and 67.7% coil vs 45.0% other). This is a raw structural-composition difference not captured by residue type/RSA/Cα RMSF/sidechain mobility.", ""]
    # unadjusted diffs/perms for dssp and collective
    lines += ["## 2. Higher-order collective Cα metrics: no positive ENS-only or SLAE-only excess", "", "| Metric | ENS-only mean | SLAE-only mean | both-high mean | other mean | Unadjusted ENS-only diff [CI], perm p | Unadjusted SLAE-only diff [CI], perm p |", "|---|---:|---:|---:|---:|---|---|"]
    # group means table stored
    for k in PRIMARY:
        rec = {}
        for g in GROUPS:
            v = d.loc[d.group == g, k].dropna().to_numpy(float); rec[g] = {"n": int(len(v)), "mean": float(v.mean()), "median": float(np.median(v))}
        cells = []
        for g in ["ENS_only", "SLAE_only"]:
            a = d.loc[d.group == g, k].dropna().to_numpy(float); o = d.loc[d.group == "other", k].dropna().to_numpy(float)
            diff = float(a.mean() - o.mean()); ci = boot_diff(a, o); pp = perm_within(d, g, k)
            rec.setdefault("unadjusted_vs_other", {})[g] = {"diff": diff, "bootstrap_ci95": ci, "perm_p": pp}; cells.append(f"{diff:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}], " + ("p<0.0001" if pp < 0.0001 else f"p={pp:.3f}"))
        summary["collective"][k] = rec
        lines.append(f"| {k} | {rec['ENS_only']['mean']:.3f} | {rec['SLAE_only']['mean']:.3f} | {rec['both_high']['mean']:.3f} | {rec['other']['mean']:.3f} | {cells[0]} | {cells[1]} |")
    lines += ["", "### Covariate-adjusted OLS (HC3)", "", "Model: metric ~ group + protein FE + residue-type FE + RSA + Cα RMSF + raw sidechain-heavy RMSF (n=377 complete cases).", "", "| Metric | n | R² | ENS-only beta [95% CI], p | SLAE-only beta [95% CI], p | both-high beta [95% CI], p |", "|---|---:|---:|---|---|---|"]
    for k in ["ca_pca_top10_var_fraction", "ca_pca_top10_rms_A", "ca_pca_top1_var_fraction", "ca_total_var_A2"]:
        dd = d.dropna(subset=[k, "sidechain_heavy_RMSF_A"]).copy()
        r = smf.ols(f"{k} ~ group + C(chain) + C(resname) + rsa_median + CA_RMSF_A + sidechain_heavy_RMSF_A", data=dd).fit(cov_type="HC3")
        rec = {"n": int(r.nobs), "R2": float(r.rsquared)}; cells = []
        for g in ["ENS_only", "SLAE_only", "both_high"]:
            key = f"group[T.{g}]"; ci = r.conf_int().loc[key]; rec[g] = {"beta": float(r.params[key]), "ci95": [float(ci[0]), float(ci[1])], "p_HC3": float(r.pvalues[key])}; cells.append(f"{rec[g]['beta']:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}], p={rec[g]['p_HC3']:.3f}")
        summary["collective"].setdefault(k, {})["adjusted_OLS"] = rec
        lines.append(f"| {k} | {int(r.nobs)} | {r.rsquared:.3f} | " + " | ".join(cells) + " |")
    lines += ["", "Top10 collective variance fraction is indistinguishable across groups (ENS-only ~0.586 vs other ~0.590; adjusted +0.011 [−0.029,+0.050] p=.597). Top10 collective RMS is numerically lower raw for ENS-only (−0.087 Å) and not higher after adjustment (+0.048 [−0.006,+0.103] p=.080). PC1-dominance fraction is slightly lower in SLAE-only adjusted (−0.046 [−0.092,−0.001] p=.047, one of many metrics, nominal/uncorrected; raw 0.140 vs 0.197) and not altered in ENS-only. Total Cα variance differences vanish after adjustment. Overall no higher-order collective mode excess for ENS-only or SLAE-only is established by these descriptors.", ""]
    # Hbond lead re-test
    lines += ["## 3. Re-test of round-3 ENS-only backbone H-bond lead: explained by secondary structure", "", "Outcome `bb_degree_total_mean` (backbone N(non-PRO)–O proxy ≤3.5 Å |i−j|≥2, from round 3). OLS HC3.", "", "| Model | n | R² | ENS-only beta [95% CI], p | SLAE-only beta [95% CI], p | both-high beta [95% CI], p |", "|---|---:|---:|---|---|---|"]
    dd = d.dropna(subset=["bb_degree_total_mean", "sidechain_heavy_RMSF_A"]).copy()
    forms = [("Base: protein+residue-type FE+RSA+Cα RMSF+sidechain RMSF (round3 model)", "bb_degree_total_mean ~ group + C(chain) + C(resname) + rsa_median + CA_RMSF_A + sidechain_heavy_RMSF_A"), ("+ DSSP helix occupancy + strand occupancy", "bb_degree_total_mean ~ group + C(chain) + C(resname) + rsa_median + CA_RMSF_A + sidechain_heavy_RMSF_A + dssp_H_occ + dssp_E_occ"), ("DSSP H+E only with protein+residue-type FE (no RSA/mobility)", "bb_degree_total_mean ~ group + C(chain) + C(resname) + dssp_H_occ + dssp_E_occ")]
    for label, form in forms:
        r = smf.ols(form, data=dd).fit(cov_type="HC3"); rec = {"n": int(r.nobs), "R2": float(r.rsquared)}; cells = []
        for g in ["ENS_only", "SLAE_only", "both_high"]:
            key = f"group[T.{g}]"; ci = r.conf_int().loc[key]; rec[g] = {"beta": float(r.params[key]), "ci95": [float(ci[0]), float(ci[1])], "p_HC3": float(r.pvalues[key])}; cells.append(f"{rec[g]['beta']:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}], p={rec[g]['p_HC3']:.3f}")
        if "+ DSSP" in label:
            for c in ["dssp_H_occ", "dssp_E_occ"]:
                ci = r.conf_int().loc[c]; rec[c] = {"beta": float(r.params[c]), "ci95": [float(ci[0]), float(ci[1])], "p_HC3": float(r.pvalues[c])}
        summary["hbond_lead_ss_adjustment"][label] = rec
        lines.append(f"| {label} | {int(r.nobs)} | {r.rsquared:.3f} | " + " | ".join(cells) + " |")
    coefH = summary["hbond_lead_ss_adjustment"]["+ DSSP helix occupancy + strand occupancy"]["dssp_H_occ"]
    lines += ["", f"Helix occupancy coefficient on backbone proxy degree: {coefH['beta']:+.3f} per unit occupancy [{coefH['ci95'][0]:+.3f}, {coefH['ci95'][1]:+.3f}], p={coefH['p_HC3']:.2e}. ENS-only coefficient flips from +0.429 (p=.038) to −0.269 [−0.679,+0.140] p=.197 after adding helix+strand occupancy; R² rises 0.341→0.681. **The round-3 ENS-only backbone coordination lead is therefore downgraded: it is essentially alpha-helix secondary-structure enrichment, not an independent higher-order backbone-network signature beyond secondary structure.**", ""]
    # correlations
    lines += ["## 4. Spearman correlations", "", "| Metric | RSA | Cα RMSF | raw sidechain RMSF | ENS resid_z | SLAE resid_z |", "|---|---:|---:|---:|---:|---:|"]
    for k in ["bb_degree_total_mean", "dssp_H_occ", "dssp_E_occ", "dssp_C_occ", "ca_pca_top10_var_fraction", "ca_pca_top10_rms_A", "ca_pca_top1_var_fraction"]:
        rec = {}; cells = []
        for c in ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "resid_z", "slae_angular_resid_z"]:
            s = d[[k, c]].dropna(); rho = float(spearmanr(s[k], s[c]).statistic); rec[c] = {"rho": rho, "n": int(len(s))}; cells.append(f"{rho:+.3f} (n={len(s)})")
        summary["correlations"][k] = rec
        lines.append(f"| {k} | " + " | ".join(cells) + " |")
    lines += ["", "Backbone proxy degree tracks helix occupancy strongly (ρ=+0.666) and coil occupancy negatively (−0.595). DSSP occupancies are essentially uncorrelated with the model residuals (helix vs ENS/SLAE resid −0.005/−0.012; strand −0.012/+0.035; coil +0.006/+0.026); collective Cα metrics also weakly related (top10 fraction vs ENS/SLAE −0.024/−0.043; top10 RMS +0.011/+0.037). Thus helix enrichment characterizes ENS-only membership but does not globally rank either model residual.", ""]
    # matching collective
    lines += ["## 5. Nearest-neighbour matched sensitivity for collective metrics", "", "Same protein, exact residue type, nearest on RSA+Cα RMSF+raw sidechain RMSF from `other`; paired bootstrap CI.", "", "| Metric | ENS-only diff [CI], positive pairs | SLAE-only diff [CI] | both-high diff [CI] |", "|---|---|---|---|"]
    mc = ["ca_pca_top10_var_fraction", "ca_pca_top10_rms_A", "ca_pca_top1_var_fraction"]
    for k in mc:
        cells = []
        for g in ["ENS_only", "SLAE_only", "both_high"]:
            res = nn_match(d, g, k, ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A"]); summary["matched_collective"].setdefault(k, {})[g] = res
            cells.append(f"{res['mean_paired_diff']:+.3f} [{res['bootstrap_ci95'][0]:+.3f}, {res['bootstrap_ci95'][1]:+.3f}], {res['positive_pairs']}/{res['n_matched']}")
        lines.append(f"| {k} | " + " | ".join(cells) + " |")
    lines += ["", "## 6. Verdict and representation-sensitivity artefact check", "", "1. **Round-3 'new ENS-only lead' is withdrawn as an independent signature.** ENS-only residues are strongly helix-enriched (mean helix occupancy 0.652 vs 0.283 other; median 0.952), helix occupancy is the main driver of backbone N–O proxy degree, and adding DSSP helix+strand occupancy removes the ENS-only adjusted coefficient (+0.429→−0.269, CI crosses zero; R² 0.341→0.681). The earlier positive adjusted/matched result is therefore explained by secondary-structure embedding; do not cite it as higher-order coordination beyond conventional structure. It remains a useful descriptive observation that ENS-only membership is helix-rich whereas SLAE-only/both-high are coil-rich.", "2. **Higher-order collective Cα modes do not rescue an ENS-only or SLAE-only increment:** top10 collective variance fraction identical (adjusted ENS +0.011 p=.60; SLAE −0.031 p=.25), top10 collective RMS not positively elevated, total variance differences vanish after adjustment; matched collective differences all exploratory and CIs in table. Isolated nominal lower PC1-dominance in SLAE-only (−0.046 p=.047 uncorrected) has unclear meaning and is not interpreted as mechanism/confirmed.", "3. **Representation-sensitivity/artefact check limited:** workspace contains only the single reported ENSEMBITS checkpoint `bioemu_cath_misato_lam10/best.pt` (plus SLAE checkpoints); no alternative/shuffled/undertrained ENSEMBITS checkpoint is available without retraining. We did not retrain or fabricate an ablation. Therefore an encoder-specific sensitivity to alpha-helical backbone geometry remains an untested alternative explanation for the helix-rich ENS-only membership; DSSP occupancy is not correlated with residual rank globally, which argues against a simple global helix bias of the residual but does not rule out threshold/selection effects.", "4. **Next:** the hypothesis that ENS-only membership partly reflects helix-specific ENSEMBITS latent sensitivity vs SLAE should be tested by within-helix stratification / token-level analysis and, if possible, alternative checkpoint or perturbation ablations. No mechanism/functional claim. All Tier 0 exploratory, many metrics, small n=18/19/20, no multiplicity correction.", "", "Outputs: `dssp_secondary_structure_occupancy.csv`, `backbone_geometry_collective_profiles.csv`/`.provenance.json`/`.audit.log`, `backbone_geometry_collective_summary.json`, this Markdown summary, scripts `audit_backbone_geometry_collective.py`, `summarize_backbone_geometry_collective.py`.", ""]
    (OUT / "backbone_geometry_collective_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "backbone_geometry_collective_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote backbone_geometry_collective_summary.json/.md")


if __name__ == "__main__":
    main()
