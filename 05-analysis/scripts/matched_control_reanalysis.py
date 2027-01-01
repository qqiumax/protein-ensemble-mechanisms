#!/usr/bin/env python3
"""Matched-control / permutation / covariate-adjusted reanalysis of corrected ENS-only and SLAE-only groups.

Tier 0 exploratory, in-sample, three discovery proteins only. Reads the corrected canonical
per-residue table. Questions:
(A) Do raw signatures of ENS-only / SLAE-only groups (raw sidechain-heavy RMSF, RSA,
    CA RMSF, charged-residue fraction, terminal proximity) differ from `other` residues,
    and do they survive residue-type/protein/Cα/exposure/mobility controls?
(B) Do corrected χ2/χ3 torsional amplitude and occupancy-entropy differences in
    SLAE-only (and ENS-only) survive residue type/protein adjustment and raw
    sidechain-mobility/RSA/CA/χ1 matching controls?

Methods (all prespecified in this script, exploratory): within-protein label permutation
for unadjusted raw differences; percentile bootstrap mean differences; OLS with HC3
heteroskedasticity-robust covariance for sequential covariate adjustment; 1:1 nearest-
neighbor matching with replacement from `other` within same protein and exact residue
type (fallback other protein same residue type only if none), plus all same-type/same-
protein controls comparison. Paired bootstrap percentile CIs resample target pairs.
No multiple-testing correction; p/CI descriptive. Matching with replacement and small n
(especially χ3 ENS-only n=4, SLAE-only n=9) make inference fragile.
"""
from __future__ import annotations
import json, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import fisher_exact

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "05-analysis" / "results" / "slae_panel"
B = 20000
SEED = 20271101
rng = np.random.default_rng(SEED)
GROUPS = ["other", "ENS_only", "SLAE_only", "both_high"]
RAW_OUT = ["sidechain_heavy_RMSF_A", "rsa_median", "CA_RMSF_A"]
TORS = ["chi1_circvar", "chi1_occ_entropy_mean", "chi2_circvar_mean", "chi2_occ_entropy_mean", "chi3_circvar_mean", "chi3_occ_entropy_mean"]


def boot_mean_diff(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    d = a[rng.integers(0, len(a), size=(B, len(a)))].mean(1) - b[rng.integers(0, len(b), size=(B, len(b)))].mean(1)
    return [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))]


def perm_within_protein(m, grp, outcome):
    d = m[m.group.isin([grp, "other"])].dropna(subset=[outcome]).copy()
    obs = float(d.loc[d.group == grp, outcome].mean() - d.loc[d.group == "other", outcome].mean())
    counts = d[d.group == grp].groupby("chain").size().to_dict()
    chains = []
    for c, g in d.groupby("chain"):
        chains.append((g[outcome].to_numpy(float), int(counts.get(c, 0))))
    perms = np.empty(B)
    for b in range(B):
        sg = []; so = []
        for vals, n in chains:
            idx = rng.permutation(len(vals)); sg.append(vals[idx[:n]]); so.append(vals[idx[n:]])
        perms[b] = np.concatenate(sg).mean() - np.concatenate(so).mean()
    p = (1 + np.sum(np.abs(perms) >= abs(obs))) / (B + 1)
    return float(p)


def ci_from(model, key):
    ci = model.conf_int().loc[key]
    return {"beta": float(model.params[key]), "ci95": [float(ci[0]), float(ci[1])], "p_HC3": float(model.pvalues[key])}


# ---------- nearest-neighbor matching ----------
def nn_match(m, grp, outcome, covs):
    t = m[(m.group == grp) & m[outcome].notna()].copy()
    pool = m[(m.group == "other") & m[outcome].notna()].copy()
    sd = {c: float(pool[c].astype(float).std(ddof=1)) or 1.0 for c in covs}
    rows = []
    for idx, tr in t.iterrows():
        cand = pool[pool.resname == tr.resname]
        same_chain = cand[cand.chain == tr.chain]
        mtype = "same_protein_exact_resname"
        if len(same_chain) > 0:
            cand = same_chain
        else:
            mtype = "other_protein_exact_resname"
        dist = np.zeros(len(cand))
        for c in covs:
            dist += ((cand[c].astype(float) - tr[c]) / sd[c]).to_numpy() ** 2
        ctrl = cand.iloc[int(np.argmin(dist))]
        rows.append({"match": ctrl.name, "type": mtype, "y_t": float(tr[outcome]), "y_c": float(ctrl[outcome]), "diff": float(tr[outcome] - ctrl[outcome])})
    r = pd.DataFrame(rows)
    diffs = r["diff"].to_numpy(float)
    bs = diffs[rng.integers(0, len(diffs), size=(B, len(diffs)))].mean(1)
    matched_ctrl = pool.loc[r["match"].to_numpy()]
    balance = {}
    for c in list(covs) + [outcome]:
        sdall = float(pool[c].astype(float).std(ddof=1))
        tm = float(t[c].astype(float).mean()); om = float(pool[c].astype(float).mean()); cm = float(matched_ctrl[c].astype(float).mean())
        balance[c] = {"target_mean": tm, "all_other_mean": om, "matched_control_mean": cm, "smd_before": (tm - om) / sdall, "smd_after": (tm - cm) / sdall}
    out = {"n_targets": int(len(t)), "n_matched": int(len(r)), "n_same_protein_exact_resname": int((r.type == "same_protein_exact_resname").sum()), "n_unique_controls": int(r.match.nunique()), "mean_paired_diff": float(diffs.mean()), "paired_bootstrap_ci95": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))], "median_paired_diff": float(np.median(diffs)), "balance": balance}
    return out


def exact_type_all_controls(m, grp, outcome):
    t = m[(m.group == grp) & m[outcome].notna()].copy()
    pool = m[(m.group == "other") & m[outcome].notna()].copy()
    diffs = []; nctrl = []
    for _, tr in t.iterrows():
        c = pool[(pool.chain == tr.chain) & (pool.resname == tr.resname)]
        if len(c) == 0:
            continue
        diffs.append(float(tr[outcome] - c[outcome].mean())); nctrl.append(int(len(c)))
    diffs = np.asarray(diffs, float)
    bs = diffs[rng.integers(0, len(diffs), size=(B, len(diffs)))].mean(1)
    return {"n_targets": int(len(t)), "n_matched": int(len(diffs)), "mean_diff_vs_mean_of_all_same_protein_same_type_other_controls": float(diffs.mean()), "bootstrap_ci95": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))], "median_number_of_controls_per_target": float(np.median(nctrl))}


def main():
    m = pd.read_csv(OUT / "cross_model_disagreement_with_chi123.csv")
    m["group"] = pd.Categorical(m.group, categories=GROUPS)
    m["charged"] = m.resname.isin(["ASP", "GLU", "LYS", "ARG"])
    maxres = m.groupby("chain").resid.transform("max")
    m["terminal"] = (m.resid == 1) | (m.resid == maxres)
    summary = {"tier": "Tier 0 exploratory, in-sample discovery three proteins", "data": "05-analysis/results/slae_panel/cross_model_disagreement_with_chi123.csv (corrected canonical)", "script": "05-analysis/scripts/matched_control_reanalysis.py", "seed": SEED, "B": B, "groups_n": m.group.value_counts().reindex(GROUPS).to_dict(), "caveats": "No multiple-testing correction; HC3 p-values and bootstrap CIs descriptive; matching uses replacement; small n for selective groups especially chi3 (ENS-only n=4, SLAE-only n=9); three non-homologous proteins pooled with fixed effects only; not confirmatory.", "raw_signatures": {}, "torsion_sequential_models": {}, "torsion_matching": {}}
    lines = ["# Matched-control / covariate-adjusted reanalysis of ENS-only and SLAE-only groups", "", "Date: 2027-01-01. **Tier 0 exploratory, in-sample, three discovery proteins only; not confirmatory.** Script `05-analysis/scripts/matched_control_reanalysis.py`; machine-readable output `matched_control_reanalysis.json`. Input is the corrected canonical per-residue table (`cross_model_disagreement_with_chi123.csv`); no superseded values used.", "", "Methods: within-protein label permutation (B=20,000) for unadjusted raw differences; percentile bootstrap for mean differences; OLS with HC3 robust covariance for sequential covariate adjustment; 1:1 nearest-neighbour matching with replacement from `other` within same protein and exact residue type, plus comparison with the mean of all same-protein same-residue-type `other` controls. Paired bootstrap CIs resample target pairs. No multiple-testing correction; small n; descriptive only.", ""]

    # ---------------- Part A raw signatures ----------------
    lines += ["## A. Raw group signatures: unadjusted and adjusted", "", "| Group | Signature | Group mean (n) | other mean (n) | Unadjusted diff [95% bootstrap CI] | Within-protein perm p | Adjusted OLS beta [95% HC3 CI], p |", "|---|---|---:|---:|---:|---:|---|"]
    covmap = {"sidechain_heavy_RMSF_A": ["rsa_median", "CA_RMSF_A"], "rsa_median": ["sidechain_heavy_RMSF_A", "CA_RMSF_A"], "CA_RMSF_A": ["sidechain_heavy_RMSF_A", "rsa_median"]}
    models_text = {"sidechain_heavy_RMSF_A": "adjusted for protein + residue type + RSA + CA RMSF", "rsa_median": "adjusted for protein + residue type + sidechain RMSF + CA RMSF", "CA_RMSF_A": "adjusted for protein + residue type + sidechain RMSF + RSA"}
    for grp in ["ENS_only", "SLAE_only"]:
        for out in RAW_OUT:
            a = m[(m.group == grp)][out].dropna(); b = m[(m.group == "other")][out].dropna()
            diff = float(a.mean() - b.mean()); ci = boot_mean_diff(a, b); p_perm = perm_within_protein(m, grp, out)
            d = m.dropna(subset=[out, "sidechain_heavy_RMSF_A"]).copy()
            f = f"{out} ~ group + C(chain) + C(resname) + " + " + ".join(covmap[out])
            r = smf.ols(f, data=d).fit(cov_type="HC3")
            key = f"group[T.{grp}]"; est = ci_from(r, key)
            summary["raw_signatures"][f"{grp}__{out}"] = {"group_mean": float(a.mean()), "group_n": int(len(a)), "other_mean": float(b.mean()), "other_n": int(len(b)), "unadjusted_diff": diff, "bootstrap_ci95": ci, "within_protein_perm_p": p_perm, "adjusted_OLS": {"model": models_text[out], "n": int(r.nobs), "R2": float(r.rsquared), **est}}
            lines.append(f"| {grp} | {out} | {a.mean():.3f} ({len(a)}) | {b.mean():.3f} ({len(b)}) | {diff:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}] | {p_perm:.4f} | {est['beta']:+.3f} [{est['ci95'][0]:+.3f}, {est['ci95'][1]:+.3f}], p={est['p_HC3']:.3f} |")
    # charged + terminal
    charged = {}
    for grp in ["ENS_only", "SLAE_only", "both_high"]:
        a = m[m.group == grp]; b = m[m.group == "other"]
        tab = [[int(a.charged.sum()), int((~a.charged).sum())], [int(b.charged.sum()), int((~b.charged).sum())]]
        orr, p = fisher_exact(tab, alternative="two-sided")
        pp = perm_within_protein(m, grp, "charged")
        charged[grp] = {"charged_n": tab[0][0], "n": len(a), "fraction": float(a.charged.mean()), "other_charged_n": tab[1][0], "other_n": len(b), "other_fraction": float(b.charged.mean()), "fisher_OR": float(orr), "fisher_p": float(p), "within_protein_perm_p": float(pp)}
        lines += [f"- **Charged residues (D/E/K/R) {grp}:** {tab[0][0]}/{len(a)} = {a.charged.mean():.1%} vs other {tab[1][0]}/{len(b)} = {b.charged.mean():.1%}; Fisher OR {orr:.2f}, two-sided p={p:.4f}; within-protein permutation p={pp:.4f} (uncorrected, exploratory)."]
    term = m[m.terminal]
    term_summary = {"n_terminal_residues": int(len(term)), "terminal_group_counts": term.group.value_counts().to_dict(), "selective_nonterminal_n": int(m[(~m.terminal) & m.group.isin(["ENS_only", "SLAE_only"])].shape[0])}
    summary["raw_signatures"]["charged_fraction"] = charged
    summary["raw_signatures"]["terminal_proximity"] = term_summary
    lines += [f"- **Terminal proximity:** all {len(term)} terminal residues (first/last of each chain) are in `other`; {term_summary['selective_nonterminal_n']} ENS-only/SLAE-only residues are all non-terminal. Termini therefore do not confound the selective groups, but this is in-sample structure of threshold groups.", ""]

    # ---------------- Part A matching ----------------
    lines += ["### A2. Nearest-neighbour matched controls for raw signatures", "", "Match is 1:1 with replacement from `other`, same protein and exact residue type, nearest on the two *other* conventional covariates (not on the outcome).", "", "| Group | Outcome | Matching covariates | n pairs | Mean paired diff [95% bootstrap CI] | Target / matched-control means | Absolute SMD before -> after |", "|---|---|---|---:|---:|---:|---|"]
    sig_covs = {"sidechain_heavy_RMSF_A": ["rsa_median", "CA_RMSF_A"], "rsa_median": ["sidechain_heavy_RMSF_A", "CA_RMSF_A"], "CA_RMSF_A": ["sidechain_heavy_RMSF_A", "rsa_median"]}
    for grp in ["ENS_only", "SLAE_only"]:
        for out in RAW_OUT:
            covs = sig_covs[out]
            res = nn_match(m, grp, out, covs); ex = exact_type_all_controls(m, grp, out)
            summary["raw_signatures"].setdefault("matching", {})[f"{grp}__{out}"] = {"nearest_neighbor": res, "all_same_type_same_protein_controls": ex}
            b = res["balance"][out]; bal_txt = "; ".join(f"{c}: {abs(res['balance'][c]['smd_before']):.2f}->{abs(res['balance'][c]['smd_after']):.2f}" for c in covs)
            lines.append(f"| {grp} | {out} | {' + '.join(covs)} | {res['n_matched']} ({res['n_same_protein_exact_resname']} same protein) | {res['mean_paired_diff']:+.3f} [{res['paired_bootstrap_ci95'][0]:+.3f}, {res['paired_bootstrap_ci95'][1]:+.3f}] | {b['target_mean']:.3f} / {b['matched_control_mean']:.3f} | {bal_txt} |")
    lines += ["", "All-target vs mean of all same-protein same-residue-type `other` controls (sensitivity; no covariate selection):"]
    for grp in ["ENS_only", "SLAE_only"]:
        for out in RAW_OUT:
            ex = summary["raw_signatures"]["matching"][f"{grp}__{out}"]["all_same_type_same_protein_controls"]
            lines.append(f"- {grp}, {out}: mean diff {ex['mean_diff_vs_mean_of_all_same_protein_same_type_other_controls']:+.3f} [{ex['bootstrap_ci95'][0]:+.3f}, {ex['bootstrap_ci95'][1]:+.3f}], n={ex['n_matched']}, median {ex['median_number_of_controls_per_target']:.0f} controls/target.")
    lines.append("")

    # ---------------- Part B sequential models ----------------
    specs = [("M0 protein only", "C(chain)"), ("M1 + residue type", "C(chain) + C(resname)"), ("M2 + RSA + CA RMSF", "C(chain) + C(resname) + rsa_median + CA_RMSF_A"), ("M3 + sidechain RMSF", "C(chain) + C(resname) + rsa_median + CA_RMSF_A + sidechain_heavy_RMSF_A"), ("M4 + chi1 circvar", "C(chain) + C(resname) + rsa_median + CA_RMSF_A + sidechain_heavy_RMSF_A + chi1_circvar")]
    lines += ["## B. Corrected torsion amplitude/occupancy: sequential covariate-adjusted models", "", "OLS coefficients are adjusted mean differences vs `other` on the raw 0–1 scale, HC3 robust CIs/p. The key question is whether positive SLAE-only coefficients survive conventional adjustment, especially raw sidechain-heavy RMSF (M3). χ1 outcomes omit M4 because χ1 amplitude is the outcome itself.", ""]
    for out in TORS:
        req = [out, "rsa_median", "CA_RMSF_A", "sidechain_heavy_RMSF_A"] + (["chi1_circvar"] if out.startswith(("chi2", "chi3")) else [])
        d = m.dropna(subset=req).copy()
        summary["torsion_sequential_models"][out] = {"n": int(len(d)), "group_n": d.group.value_counts().reindex(GROUPS).to_dict(), "models": {}}
        lines += [f"### {out} (n={len(d)}; group n: " + ", ".join(f"{g}={int((d.group == g).sum())}" for g in GROUPS) + ")", "", "| Model | R² | SLAE-only beta [95% HC3 CI], p | ENS-only beta [95% HC3 CI], p | both-high beta [95% HC3 CI], p |", "|---|---:|---|---|---|"]
        for label, covs in specs:
            if out.startswith("chi1") and "chi1_circvar" in covs:
                continue
            r = smf.ols(f"{out} ~ group + {covs}", data=d).fit(cov_type="HC3")
            rec = {"covariates": covs, "R2": float(r.rsquared)}
            cells = []
            for grp in ["SLAE_only", "ENS_only", "both_high"]:
                est = ci_from(r, f"group[T.{grp}]"); rec[grp] = est
                cells.append(f"{est['beta']:+.3f} [{est['ci95'][0]:+.3f}, {est['ci95'][1]:+.3f}], p={est['p_HC3']:.3f}")
            summary["torsion_sequential_models"][out]["models"][label] = rec
            lines.append(f"| {label} | {r.rsquared:.3f} | " + " | ".join(cells) + " |")
        lines.append("")
    lines += ["Reading of sequential models: χ2 amplitude in SLAE-only is nominally higher after residue type/exposure adjustment (M1/M2) but the coefficient drops by roughly half and its CI crosses zero once raw sidechain-heavy RMSF is added (M3); χ2 entropy and both χ3 outcomes are already compatible with zero after residue-type adjustment or earlier. χ1 amplitude/entropy show no positive selective effect (if anything SLAE-only χ1 amplitude is lower after sidechain RMSF adjustment).", ""]

    # ---------------- Part B matching ----------------
    lines += ["## C. Corrected torsion outcomes: matched-control sensitivity", "", "Primary matching: 1:1 nearest-neighbour with replacement from `other`, same protein and exact residue type, on raw sidechain-heavy RMSF + RSA + CA RMSF + χ1 circular variance. Tight sensitivity: same but nearest on raw sidechain-heavy RMSF alone. Paired bootstrap CIs resample target residues; they do not capture matching/control uncertainty.", "", "| Group | Outcome | Matching | n pairs | Mean paired diff [95% bootstrap CI] | Target / matched-control raw sidechain RMSF | SMD after matching (sidechain, RSA, CA, χ1) |", "|---|---|---|---:|---:|---:|---|"]
    tor_out = ["chi2_circvar_mean", "chi2_occ_entropy_mean", "chi3_circvar_mean", "chi3_occ_entropy_mean"]
    for grp in ["ENS_only", "SLAE_only"]:
        for out in tor_out:
            rec = {}
            for mlabel, covs in [("primary_NN4", ["sidechain_heavy_RMSF_A", "rsa_median", "CA_RMSF_A", "chi1_circvar"]), ("tight_sidechain_only", ["sidechain_heavy_RMSF_A"])]:
                res = nn_match(m, grp, out, covs); rec[mlabel] = {k: v for k, v in res.items() if k != "balance"}; rec[mlabel]["balance"] = res["balance"]
                bal = res["balance"]; smd = "; ".join(f"{c.split('_')[0]} {abs(bal[c]['smd_after']):.2f}" for c in covs)
                scovs = ["sidechain", "RSA", "CA", "chi1"] if len(covs) == 4 else ["sidechain"]
                smdvals = []
                for c, tag in zip(covs, scovs):
                    smdvals.append(f"{tag} {abs(bal[c]['smd_after']):.2f}")
                lines.append(f"| {grp} | {out} | {mlabel} | {res['n_matched']} | {res['mean_paired_diff']:+.3f} [{res['paired_bootstrap_ci95'][0]:+.3f}, {res['paired_bootstrap_ci95'][1]:+.3f}] | {bal['sidechain_heavy_RMSF_A']['target_mean']:.3f} / {bal['sidechain_heavy_RMSF_A']['matched_control_mean']:.3f} | {', '.join(smdvals)} |")
            summary["torsion_matching"][f"{grp}__{out}"] = rec
    lines += ["", "Note: even the tight sidechain-only matches leave SLAE-only targets about 0.23 Å more mobile than their matched controls, showing incomplete overlap on raw mobility; matched differences therefore cannot be read as 'beyond conventional mobility'. This is why the covariate-adjusted M3 model is the stricter test of incremental information.", ""]

    # ---------------- interpretation ----------------
    lines += ["## D. Bottom line (Tier 0 exploratory)", "", "1. **Raw signatures do not show strong, robust differences from `other` once conventional composition/exposure/backbone flexibility are considered.** Unadjusted pooled differences are modest and within-protein permutation p values are all >0.15. OLS adjusted: SLAE-only raw sidechain-heavy RMSF +0.122 Å HC3 CI [−0.026,+0.270] p=.105; ENS-only −0.068 [−0.161,+0.026] p=.156; RSA differences collapse for SLAE-only (+0.001) and are not significant for ENS-only (+0.065 p=.117); CA RMSF ENS-only +0.019 CI crosses zero. For SLAE-only CA RMSF the adjusted coefficient is negative (−0.124 Å [−0.234,−0.014], p=.028) while the unadjusted raw difference is null; this conditional association is post-hoc/suppressor-like and exploratory. Matching gives a larger SLAE-only sidechain RMSF difference (+0.311 Å [0.068,0.602]) than model adjustment while all-same-type-control difference is +0.204 Å [−0.074,+0.557]; the direction is suggestive but estimator-dependent, not a robust confirmed group signature.", "2. **The one composition signal is SLAE-only enrichment of charged residues:** 9/19 (47.4%) vs 77/336 (22.9%) other, Fisher OR 3.03 p=.0249, within-protein permutation p=.0262 (uncorrected; small n). ENS-only 5/18 (27.8%) vs other is not enriched (p=.58). Both groups are entirely non-terminal, so terminal proximity is not a confounder but also cannot explain selectivity.", "3. **χ2/χ3 torsion differences are largely explained by conventional covariates.** Matched controls reproduce pooled SLAE-only higher χ2 amplitude/entropy (+0.16 amplitude, +0.17 entropy; CIs exclude zero) and exact same-type controls are similar (+0.14/+0.15), but matching is incomplete on raw mobility (targets ~0.23 Å more mobile). In the sequential OLS, adding raw sidechain-heavy RMSF halves the χ2 amplitude coefficient from +0.120 to +0.043 (CI [−0.035,+0.121], p=.28) and χ2 entropy from +0.122 to +0.033 (CI [−0.060,+0.126]); both-high loses its χ2 excess. χ3 SLAE-only differences vanish after residue-type adjustment already (amplitude +0.030 CI [−0.164,+0.223]; entropy +0.051 CI [−0.081,+0.183]) and matched CIs include zero. ENS-only shows no positive torsion excess (some negative point estimates for χ3 entropy, tiny n).", "4. **Verdict:** the weak pooled longer-torsion width/occupancy signal in SLAE-only is not established beyond residue type/protein/exposure/backbone mobility/χ1. The matched result is compatible with a residual χ2 amplitude/occupancy difference not captured by our nearest controls, but covariate-adjusted analysis attributes most of it to conventional raw sidechain mobility. This is a hypothesis for prospective matched or perturbation tests, not a mechanism. Raw torsions remain Tier 0 descriptive; do not write them as confirmed phenotype of SLAE-only.", "5. Next priorities: higher-order backbone geometry/artefact checks for ENS-only; systematic H-bond/contact proxy group comparison for SLAE-only; external coverage; protocol freeze. No new claims beyond exploratory.", "", "Canonical outputs: `matched_control_reanalysis.json` (all estimates), this Markdown summary, script `05-analysis/scripts/matched_control_reanalysis.py`.", ""]
    (OUT / "matched_control_reanalysis.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "matched_control_reanalysis.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote matched_control_reanalysis.json/.md")


if __name__ == "__main__":
    main()
