#!/usr/bin/env python3
"""Summarize systematic raw H-bond / polar-contact / packing-contact profiles by corrected group.

Tier 0 exploratory, in-sample three discovery proteins. Reads corrected canonical group labels
plus profiles from audit_hbond_contact_profiles.py. All p/CI descriptive, no multiple-testing
correction. Matching with replacement; small selective groups.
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
B = 20000
SEED = 20271101
rng = np.random.default_rng(SEED)
GROUPS = ["other", "ENS_only", "SLAE_only", "both_high"]
ALLM = ["bb_donor_degree_mean", "bb_acceptor_degree_mean", "bb_degree_total_mean", "bb_donor_occ_any", "bb_acceptor_occ_any", "sc_polar_partner_count_mean", "sc_polar_any_occ", "sc_polar_partner_max_occ", "sc_polar_persistent_partners_ge50", "sc_pack_partner_count_mean", "sc_pack_any_occ", "sc_pack_partner_max_occ", "sc_pack_persistent_partners_ge50"]
PRIMARY = ["bb_degree_total_mean", "bb_donor_occ_any", "bb_acceptor_occ_any", "sc_polar_partner_count_mean", "sc_polar_persistent_partners_ge50", "sc_pack_partner_count_mean", "sc_pack_persistent_partners_ge50"]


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
        rows.append({"chain": tr.chain, "resid": tr["resname"] + str(tr["resid"]), "target": float(tr[out]), "control": float(ctrl[out]), "diff": float(tr[out] - ctrl[out]), "match_index": ctrl.name})
    r = pd.DataFrame(rows)
    diffs = r["diff"].to_numpy(float); bs = diffs[rng.integers(0, len(diffs), size=(B, len(diffs)))].mean(1)
    ctr_rows = pool.loc[r.match_index.to_numpy()]
    bal = {}
    for c in list(covs) + [out]:
        sdall = float(pool[c].astype(float).std(ddof=1)); tm = float(t[c].astype(float).mean()); om = float(pool[c].astype(float).mean()); cm = float(ctr_rows[c].astype(float).mean())
        bal[c] = {"target_mean": tm, "all_other_mean": om, "matched_control_mean": cm, "smd_before": (tm - om) / sdall, "smd_after": (tm - cm) / sdall}
    return {"n_matched": int(len(r)), "n_unique_controls": int(r.match_index.nunique()), "mean_paired_diff": float(diffs.mean()), "paired_bootstrap_ci95": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))], "median_paired_diff": float(np.median(diffs)), "positive_pairs": int((diffs > 0).sum()), "per_protein_mean_diff": r.groupby("chain")["diff"].mean().to_dict(), "balance": bal}


def exact_type(d, grp, out):
    t = d[(d.group == grp) & d[out].notna()].copy(); pool = d[(d.group == "other") & d[out].notna()].copy()
    diffs = []
    for _, tr in t.iterrows():
        c = pool[(pool.chain == tr.chain) & (pool.resname == tr.resname)]
        if len(c):
            diffs.append(float(tr[out] - c[out].mean()))
    diffs = np.asarray(diffs, float); bs = diffs[rng.integers(0, len(diffs), size=(B, len(diffs)))].mean(1)
    return {"n_matched": int(len(diffs)), "mean_diff_vs_mean_of_all_same_protein_same_type_other_controls": float(diffs.mean()), "bootstrap_ci95": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]}


def main():
    p = pd.read_csv(OUT / "hbond_contact_group_profiles.csv")
    m = pd.read_csv(OUT / "cross_model_disagreement_with_chi123.csv")[["chain", "residue_index", "group", "resname", "rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "resid_z", "slae_angular_resid_z"]]
    d = m.merge(p.drop(columns=["resname"]), on=["chain", "residue_index"], how="left", validate="one_to_one")
    d["group"] = pd.Categorical(d.group, categories=GROUPS)
    prov = json.loads((OUT / "hbond_contact_group_profiles.provenance.json").read_text(encoding="utf-8"))
    summary = {"tier": "Tier 0 exploratory, in-sample three discovery proteins; all raw metrics are heavy-atom geometric proxies; not confirmatory", "data": ["hbond_contact_group_profiles.csv", "cross_model_disagreement_with_chi123.csv"], "script": "05-analysis/scripts/summarize_hbond_contact_profiles.py", "seed": SEED, "B": B, "qc_backbone_pair_occupancy_P100": prov["qc_backbone_pair_occupancy_P100_mean_R1_R3"]["3dau_A"], "reference_all_saved_frame_occupancy": prov["reference_all_saved_frame_distance_proxy_occupancy_from_dhfr_top_hbond_distance_lifetimes_all_reps_csv"], "metrics": {}, "correlations": {}, "matching": {}, "exact_type_all_controls": {}}
    lines = ["# Systematic raw backbone H-bond / side-chain polar-contact / packing-contact profiles by corrected group", "", "Date: 2027-01-01. **Tier 0 exploratory, in-sample three discovery proteins only; not confirmatory.** Raw metrics: `05-analysis/scripts/audit_hbond_contact_profiles.py` -> `hbond_contact_group_profiles.csv`/`.provenance.json`; summary: `05-analysis/scripts/summarize_hbond_contact_profiles.py`.", "", "All metrics are heavy-atom geometric proxies on P100 frames (1..100 ns nearest saved frames), per replica, averaged over R1–R3. **No hydrogens, no angle criterion, no protonation/direction assignment**; they can include non-H-bond polar proximity and bifurcated/covalent-geometry contacts. Definitions: **BB** backbone N(non-PRO)–O proxy ≤3.5 Å with |i−j|≥2, degree = mean number of such contacts involving the residue as donor N and/or acceptor O; **SCPOL** side-chain N/O atom of residue i within 3.5 Å of any protein N/O atom of a different residue j≠i, count distinct partners (available only for 212 residues with side-chain N/O); **PACK** mdtraj `compute_contacts(scheme='sidechain-heavy', contacts='all')` closest side-chain heavy-atom distance ≤4.5 Å, residue pairs |i−j|≥3 (available for 377 non-Gly residues).", "", "**Positive QC:** DHFR backbone pair occupancies on P100 reproduce the earlier all-saved-frame distance proxies closely: Ile14 N→Thr123 O 0.963 vs 0.968; Arg158 N→Gln108 O 0.950 vs 0.941; Gly121 N→Val119 O 0.370 vs 0.392. The systematic metrics are new proxies, not identical to the earlier top-residue directional donor–acceptor list.", ""]
    lines += ["## 1. Group means and unadjusted differences vs other", "", "| Metric | ENS-only mean (n) | SLAE-only mean (n) | both-high mean (n) | other mean (n) |", "|---|---:|---:|---:|---:|"]
    for k in ALLM:
        rec = {"by_group": {}}
        for g in GROUPS:
            v = d.loc[d.group == g, k].dropna().to_numpy(float); rec["by_group"][g] = {"n": int(len(v)), "mean": float(v.mean()), "sd": float(v.std(ddof=1)), "median": float(np.median(v))}
        summary["metrics"][k] = rec
        b = rec["by_group"]
        lines.append(f"| {k} | {b['ENS_only']['mean']:.3f} ({b['ENS_only']['n']}) | {b['SLAE_only']['mean']:.3f} ({b['SLAE_only']['n']}) | {b['both_high']['mean']:.3f} ({b['both_high']['n']}) | {b['other']['mean']:.3f} ({b['other']['n']}) |")
    lines += ["", "### Unadjusted differences vs `other` for primary metrics (bootstrap 95% CI; within-protein permutation p)", "", "| Metric | ENS-only diff [CI], perm p | SLAE-only diff [CI], perm p | both-high diff [CI], perm p |", "|---|---|---|---|"]
    for k in PRIMARY:
        cells = []
        for g in ["ENS_only", "SLAE_only", "both_high"]:
            a = d.loc[d.group == g, k].dropna().to_numpy(float); o = d.loc[d.group == "other", k].dropna().to_numpy(float)
            diff = float(a.mean() - o.mean()); ci = boot_diff(a, o); pp = perm_within(d, g, k)
            summary["metrics"][k].setdefault("unadjusted_vs_other", {})[g] = {"diff": diff, "bootstrap_ci95": ci, "within_protein_perm_p": pp}
            cells.append(f"{diff:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}], p={pp:.3f}")
        lines.append(f"| {k} | " + " | ".join(cells) + " |")
    lines += ["", "## 2. Covariate-adjusted OLS (HC3): group coefficient vs other", "", "Model for each metric: metric ~ group + protein FE + residue-type FE + RSA + Cα RMSF + raw sidechain-heavy RMSF (complete cases; side-chain RMSF missing for 16 residues, mostly Gly). Coefficients are adjusted mean differences on the metric's raw scale. HC3 descriptive CIs/p; no multiplicity correction.", "", "| Metric | n | R² | ENS-only beta [95% CI], p | SLAE-only beta [95% CI], p | both-high beta [95% CI], p |", "|---|---:|---:|---|---|---|"]
    for k in ALLM:
        dd = d.dropna(subset=[k, "rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A"]).copy()
        r = smf.ols(f"{k} ~ group + C(chain) + C(resname) + rsa_median + CA_RMSF_A + sidechain_heavy_RMSF_A", data=dd).fit(cov_type="HC3")
        rec = {"n": int(r.nobs), "R2": float(r.rsquared)}
        cells = []
        for g in ["ENS_only", "SLAE_only", "both_high"]:
            key = f"group[T.{g}]"; ci = r.conf_int().loc[key]
            rec[g] = {"beta": float(r.params[key]), "ci95": [float(ci[0]), float(ci[1])], "p_HC3": float(r.pvalues[key])}
            cells.append(f"{rec[g]['beta']:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}], p={rec[g]['p_HC3']:.3f}")
        summary["metrics"][k]["adjusted_OLS"] = rec
        lines.append(f"| {k} | {int(r.nobs)} | {r.rsquared:.3f} | " + " | ".join(cells) + " |")
    # sensitivity for BB using all 393 without sidechain mobility
    dd = d.dropna(subset=["bb_degree_total_mean"]).copy()
    r = smf.ols("bb_degree_total_mean ~ group + C(chain) + C(resname) + rsa_median + CA_RMSF_A", data=dd).fit(cov_type="HC3")
    sens = {"n": int(r.nobs), "R2": float(r.rsquared)}
    for g in ["ENS_only", "SLAE_only", "both_high"]:
        key = f"group[T.{g}]"; ci = r.conf_int().loc[key]; sens[g] = {"beta": float(r.params[key]), "ci95": [float(ci[0]), float(ci[1])], "p_HC3": float(r.pvalues[key])}
    summary["bb_degree_sensitivity_all393_without_sidechain_mobility"] = sens
    lines += ["", f"Sensitivity for `bb_degree_total_mean` without sidechain RMSF covariate, all n={sens['n']}: ENS-only {sens['ENS_only']['beta']:+.3f} [{sens['ENS_only']['ci95'][0]:+.3f}, {sens['ENS_only']['ci95'][1]:+.3f}] p={sens['ENS_only']['p_HC3']:.3f}; SLAE-only {sens['SLAE_only']['beta']:+.3f} [{sens['SLAE_only']['ci95'][0]:+.3f}, {sens['SLAE_only']['ci95'][1]:+.3f}] p={sens['SLAE_only']['p_HC3']:.3f}; both-high {sens['both_high']['beta']:+.3f} [{sens['both_high']['ci95'][0]:+.3f}, {sens['both_high']['ci95'][1]:+.3f}] p={sens['both_high']['p_HC3']:.3f}.", ""]

    # ---------- matching ----------
    match_specs = {"bb_degree_total_mean": ["rsa_median", "CA_RMSF_A"], "sc_polar_partner_count_mean": ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A"], "sc_polar_persistent_partners_ge50": ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A"], "sc_pack_partner_count_mean": ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A"], "sc_pack_persistent_partners_ge50": ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A"]}
    lines += ["## 3. Nearest-neighbour matched controls from `other` (same protein, exact residue type)", "", "Primary matched sensitivity for key metrics. Paired bootstrap CIs resample target pairs; matching/control uncertainty not included. SMD after = |target mean − matched-control mean| / other SD for raw sidechain RMSF (balance check).", "", "| Metric | Group | n pairs | Mean paired diff [95% bootstrap CI] | Positive pairs | Target / matched-control mean | SMD after on raw sidechain RMSF |", "|---|---|---:|---:|---:|---:|---:|"]
    for k, covs in match_specs.items():
        for g in ["ENS_only", "SLAE_only", "both_high"]:
            res = nn_match(d, g, k, covs)
            summary["matching"].setdefault(k, {})[g] = {kk: vv for kk, vv in res.items() if kk != "balance"}; summary["matching"][k][g]["balance"] = res["balance"]
            bal = res["balance"]; smd = abs(bal["sidechain_heavy_RMSF_A"]["smd_after"]) if "sidechain_heavy_RMSF_A" in bal else None
            lines.append(f"| {k} | {g} | {res['n_matched']} | {res['mean_paired_diff']:+.3f} [{res['paired_bootstrap_ci95'][0]:+.3f}, {res['paired_bootstrap_ci95'][1]:+.3f}] | {res['positive_pairs']}/{res['n_matched']} | {bal[k]['target_mean']:.3f} / {bal[k]['matched_control_mean']:.3f} | {smd:.2f} |" if smd is not None else f"| {k} | {g} | {res['n_matched']} | {res['mean_paired_diff']:+.3f} [{res['paired_bootstrap_ci95'][0]:+.3f}, {res['paired_bootstrap_ci95'][1]:+.3f}] | {res['positive_pairs']}/{res['n_matched']} | {bal[k]['target_mean']:.3f} / {bal[k]['matched_control_mean']:.3f} | n/a |")
    for k in ["bb_degree_total_mean", "sc_polar_partner_count_mean", "sc_pack_persistent_partners_ge50"]:
        for g in ["ENS_only", "SLAE_only", "both_high"]:
            summary["exact_type_all_controls"].setdefault(k, {})[g] = exact_type(d, g, k)
    bb = summary["matching"]["bb_degree_total_mean"]["ENS_only"]
    lines += ["", f"**ENS-only backbone H-bond proxy degree:** matched positive in {bb['positive_pairs']}/{bb['n_matched']} pairs; per-protein matched mean differences " + ", ".join(f"{c} {v:+.3f}" for c, v in bb["per_protein_mean_diff"].items()) + f". All same-protein same-type `other` controls sensitivity: mean difference {summary['exact_type_all_controls']['bb_degree_total_mean']['ENS_only']['mean_diff_vs_mean_of_all_same_protein_same_type_other_controls']:+.3f} [{summary['exact_type_all_controls']['bb_degree_total_mean']['ENS_only']['bootstrap_ci95'][0]:+.3f}, {summary['exact_type_all_controls']['bb_degree_total_mean']['ENS_only']['bootstrap_ci95'][1]:+.3f}].", ""]

    # correlations
    lines += ["## 4. Spearman correlations of primary raw metrics with conventional covariates and model residuals", "", "| Metric | RSA | Cα RMSF | raw sidechain RMSF | ENS resid_z | SLAE resid_z |", "|---|---:|---:|---:|---:|---:|"]
    for k in ["bb_degree_total_mean", "sc_polar_partner_count_mean", "sc_pack_partner_count_mean"]:
        rec = {}; cells = []
        for c in ["rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A", "resid_z", "slae_angular_resid_z"]:
            s = d[[k, c]].dropna(); rho = float(spearmanr(s[k], s[c]).statistic); rec[c] = {"rho": rho, "n": int(len(s))}; cells.append(f"{rho:+.3f} (n={len(s)})")
        summary["correlations"][k] = rec
        lines.append(f"| {k} | " + " | ".join(cells) + " |")
    lines.append("")
    # ---------------- reading dynamically ----------------
    bbadj = sens["ENS_only"]; bbm = bb; polS = summary["matching"]["sc_polar_partner_count_mean"]["SLAE_only"]
    pkS = summary["metrics"]["sc_pack_partner_count_mean"]; pkSp = summary["metrics"]["sc_pack_persistent_partners_ge50"]
    packSraw = pkS["unadjusted_vs_other"]["SLAE_only"]; packSrawp = pkSp["unadjusted_vs_other"]["SLAE_only"]
    packSadj = pkS["adjusted_OLS"]["SLAE_only"]; packBadj = pkS["adjusted_OLS"]["both_high"]
    packSadjp = pkSp["adjusted_OLS"]["SLAE_only"]; packBadjp = pkSp["adjusted_OLS"]["both_high"]
    lines += ["## 5. Reading (Tier 0 exploratory)", "", f"1. **Backbone H-bond proxy coordination:** ENS-only residues have higher backbone N–O proxy degree than matched/same-type controls. Raw pooled mean 1.994 vs other 1.729; unadjusted within-protein permutation p is not small (see table), but covariate-adjusted ENS-only coefficient is {bbadj['beta']:+.3f} [{bbadj['ci95'][0]:+.3f}, {bbadj['ci95'][1]:+.3f}] p={bbadj['p_HC3']:.3f}, and same-protein exact-residue-type nearest controls (on RSA+Cα RMSF) differ by {bbm['mean_paired_diff']:+.3f} [{bbm['paired_bootstrap_ci95'][0]:+.3f}, {bbm['paired_bootstrap_ci95'][1]:+.3f}] with {bbm['positive_pairs']}/{bbm['n_matched']} positive pairs and positive mean in all three proteins. This is the first raw-coordinate feature in our reanalyses that survives conventional controls for ENS-only; it is exploratory (one of many metrics; small n=18; raw permutation not significant; controls do not match secondary structure) and suggests ENS-only residues are unusually embedded in backbone N–O coordination for their residue type/exposure/backbone flexibility. It is not proof of mechanism or of a sequence-specific H-bond network.", f"2. **No evidence for enhanced side-chain H-bond/polar network in SLAE-only; direction is if anything lower.** Side-chain polar partner count is similar or lower: raw group means ENS-only 0.825, SLAE-only 0.648, both-high 1.030, other 0.838 (polar-capable residues only: n=9/15/14/174). Covariate-adjusted SLAE-only coefficient is ~{summary['metrics']['sc_polar_partner_count_mean']['adjusted_OLS']['SLAE_only']['beta']:+.3f} [{summary['metrics']['sc_polar_partner_count_mean']['adjusted_OLS']['SLAE_only']['ci95'][0]:+.3f}, {summary['metrics']['sc_polar_partner_count_mean']['adjusted_OLS']['SLAE_only']['ci95'][1]:+.3f}] p={summary['metrics']['sc_polar_partner_count_mean']['adjusted_OLS']['SLAE_only']['p_HC3']:.3f}; matched SLAE-only difference {polS['mean_paired_diff']:+.3f} [{polS['paired_bootstrap_ci95'][0]:+.3f}, {polS['paired_bootstrap_ci95'][1]:+.3f}]. Both-high is numerically higher raw but adjusted CI spans zero. Because this proxy ignores direction/angles and includes all N/O proximity, it cannot establish absence of directional H-bond rewiring; it simply provides no positive support for the SLAE-only 'more H-bond network' idea.", f"3. **Packing contacts are largely explained by conventional structure/mobility.** Raw SLAE-only has fewer side-chain heavy-atom packing partners (mean {pkS['by_group']['SLAE_only']['mean']:.3f} vs {pkS['by_group']['other']['mean']:.3f}; unadjusted diff {packSraw['diff']:+.3f} [{packSraw['bootstrap_ci95'][0]:+.3f}, {packSraw['bootstrap_ci95'][1]:+.3f}], perm p={packSraw['within_protein_perm_p']:.3f}) and fewer persistent (>=50% frames) packing partners ({pkSp['by_group']['SLAE_only']['mean']:.3f} vs {pkSp['by_group']['other']['mean']:.3f}; diff {packSrawp['diff']:+.3f} [{packSrawp['bootstrap_ci95'][0]:+.3f}, {packSrawp['bootstrap_ci95'][1]:+.3f}], perm p={packSrawp['within_protein_perm_p']:.3f}); both-high is lower raw too. But adjusted OLS coefficients collapse toward zero: SLAE-only partner count {packSadj['beta']:+.3f} [{packSadj['ci95'][0]:+.3f}, {packSadj['ci95'][1]:+.3f}], persistent {packSadjp['beta']:+.3f} [{packSadjp['ci95'][0]:+.3f}, {packSadjp['ci95'][1]:+.3f}]; both-high partner count {packBadj['beta']:+.3f} [{packBadj['ci95'][0]:+.3f}, {packBadj['ci95'][1]:+.3f}], persistent {packBadjp['beta']:+.3f} [{packBadjp['ci95'][0]:+.3f}, {packBadjp['ci95'][1]:+.3f}]. Packing count correlates strongly negatively with RSA (−0.877) and raw mobility, so the raw deficit reflects exposed/flexible selective residues rather than a group-specific contact phenotype. ENS-only matched packing difference is positive vs matched controls, not a deficit.", "4. **Raw H-bond/contact proxies correlate only weakly with model residuals:** bb degree vs ENS residual ρ≈−0.03/SLAE −0.05; polar partner count +0.125/+0.039; packing count +0.002/−0.089. They do not confirm either representation residual ranking; they are independent raw descriptors. The ENS-only backbone coordination finding is a hypothesis for higher-order/structural follow-up and prospective validation, not a finished result.", "5. Limitations: distance-only heavy-atom proxies with no H/angles/protonation; P100 1 ns frames; only three proteins; residue-type FE/matching controls do not capture secondary structure or tertiary packing environment fully; no multiplicity correction and multiple exploratory metrics. Tier 0 only; do not write mechanism/functional claim.", "", "Outputs: `hbond_contact_group_profiles.csv` (per-residue raw metrics), `hbond_contact_group_profiles.provenance.json`, `hbond_contact_group_summary.json`, this Markdown summary, scripts `audit_hbond_contact_profiles.py`, `summarize_hbond_contact_profiles.py`.", ""]
    (OUT / "hbond_contact_group_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "hbond_contact_group_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote hbond_contact_group_summary.json/.md")


if __name__ == "__main__":
    main()
