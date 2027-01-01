#!/usr/bin/env python3
"""Summarize corrected raw side-chain torsion amplitude/occupancy by corrected disagreement group.

Tier 0 exploratory, descriptive. Reads the corrected merged per-residue table written by
audit_sidechain_torsions.py. Bootstrap CIs are percentile CIs from 20,000 within-group
resamples of residues (seed 20271101); they describe pooled group-mean uncertainty only
and ignore protein clustering (n=3 proteins), so they are optimistic/descriptive, not
confirmatory. Writes JSON + Markdown summary under results/slae_panel/.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "05-analysis" / "results" / "slae_panel"
GROUPS = ["ENS_only", "SLAE_only", "both_high", "other"]
METRICS = ["chi1_circvar_mean", "chi2_circvar_mean", "chi3_circvar_mean", "chi1_dominant_occ_mean", "chi2_dominant_occ_mean", "chi3_dominant_occ_mean", "chi1_occ_entropy_mean", "chi2_occ_entropy_mean", "chi3_occ_entropy_mean"]
TARGETS = ["resid_z", "slae_angular_resid_z", "D", "sidechain_heavy_RMSF_A", "CA_RMSF_A", "rsa_median"]
B = 20000
rng = np.random.default_rng(20271101)


def boot_ci(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    d = a[rng.integers(0, len(a), size=(B, len(a)))].mean(1) - b[rng.integers(0, len(b), size=(B, len(b)))].mean(1)
    return [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))]


def main():
    m = pd.read_csv(OUT / "cross_model_disagreement_with_chi123.csv")
    prov = json.loads((OUT / "raw_sidechain_rotamer_chi123.provenance.json").read_text(encoding="utf-8"))
    ctrl = prov["positive_control_chi1_vs_corrected_conventional_covariates"]
    max_ctrl_diff = max(ctrl[pr][rr]["max_abs_diff_vs_corrected_covariate"] for pr in ["3dau_A", "7rsa_A", "2pu9_A"] for rr in ["R1", "R2", "R3"])
    merged_diff = ctrl["merged_chi1_circvar_mean_vs_corrected_chi1_circvar_max_abs_diff"]
    summary = {"tier": "Tier 0 exploratory descriptive, in-sample three discovery proteins", "source_table": "05-analysis/results/slae_panel/cross_model_disagreement_with_chi123.csv", "script": "05-analysis/scripts/summarize_sidechain_torsions.py", "bootstrap": {"B": B, "seed": 20271101, "unit": "residue within group; percentile CI; ignores protein clustering", "note": "descriptive only"}, "positive_control": prov["positive_control_chi1_vs_corrected_conventional_covariates"], "n_by_group": m.group.value_counts().to_dict(), "metrics": {}, "correlations": {}}
    lines = ["# Corrected raw side-chain torsional amplitude/occupancy audit (χ1/χ2/χ3)", "", "Date: 2027-01-01. **Tier 0 exploratory, descriptive, in-sample.** Script: `05-analysis/scripts/audit_sidechain_torsions.py`; summary: `05-analysis/scripts/summarize_sidechain_torsions.py`. Source trajectories: ATLAS v2 raw `*_prod_R{1,2,3}_fit.xtc` for `3dau_A`, `7rsa_A`, `2pu9_A`; P100 frames at 1..100 ns; mdtraj 1.11.2 `compute_chi1/2/3`; per-replica per-residue circular variance `1-|mean_t exp(iθ_t)|`, averaged over R1–R3. Rotamer occupancy: staggered wells g+ [0,120), trans [120,240), g− [240,360); dominant occupancy=max well fraction; normalized entropy=−Σp ln p/ln3; mean over replicas. This file overwrites the pre-fix canonical values.", "", f"**Positive control:** recomputed χ1 per-replica circular variance matches corrected `conventional_covariates` R1–R3 (max abs diff {max_ctrl_diff:.2e}; float32 mdtraj precision) and merged mean matches corrected `chi1_circvar` (max abs diff {merged_diff:.2e}).", "", "**Availability differs strongly by torsion** (only residues with the requisite atoms): χ1 341 residues (ENS-only 16, SLAE-only 17, both-high 17, other 291); χ2 247 (13/15/12/207); χ3 98 (4/9/5/80). χ3 group estimates rest on very small n (ENS-only 4, both-high 5).", ""]
    # amplitude and occupancy tables
    for title, ms in [("Amplitude: circular variance (higher = wider torsion distribution)", METRICS[:3]), ("Occupancy evenness: dominant occupancy and normalized entropy", METRICS[3:])]:
        lines += ["## " + title, "", "| Metric | Group | n | Mean | SD | Median |", "|---|---|---:|---:|---:|---:|"]
        for k in ms:
            for g in GROUPS:
                v = m.loc[m.group == g, k].dropna().to_numpy(float)
                lines.append(f"| {k} | {g} | {len(v)} | {v.mean():.3f} | {v.std(ddof=1):.3f} | {np.median(v):.3f} |")
        lines.append("")
    lines += ["## Bootstrap differences (descriptive, percentile 95% CI, ignores protein clustering)", "", "| Metric | SLAE-only − ENS-only | SLAE-only − other | both-high − other |", "|---|---|---|---|"]
    for k in METRICS:
        res = {}
        for g in GROUPS:
            v = m.loc[m.group == g, k].dropna().to_numpy(float)
            res[g] = {"n": int(len(v)), "mean": float(v.mean()), "sd": float(v.std(ddof=1)), "median": float(np.median(v))}
        diffs = {}
        for a, b in [("SLAE_only", "ENS_only"), ("SLAE_only", "other"), ("both_high", "other")]:
            a_v = m.loc[m.group == a, k].dropna().to_numpy(float); b_v = m.loc[m.group == b, k].dropna().to_numpy(float)
            diffs[f"{a}_minus_{b}"] = {"diff": float(a_v.mean() - b_v.mean()), "ci95": boot_ci(a_v, b_v)}
        summary["metrics"][k] = {"by_group": res, "diffs": diffs}
        lines.append(f"| {k} | {diffs['SLAE_only_minus_ENS_only']['diff']:+.3f} [{diffs['SLAE_only_minus_ENS_only']['ci95'][0]:+.3f}, {diffs['SLAE_only_minus_ENS_only']['ci95'][1]:+.3f}] | {diffs['SLAE_only_minus_other']['diff']:+.3f} [{diffs['SLAE_only_minus_other']['ci95'][0]:+.3f}, {diffs['SLAE_only_minus_other']['ci95'][1]:+.3f}] | {diffs['both_high_minus_other']['diff']:+.3f} [{diffs['both_high_minus_other']['ci95'][0]:+.3f}, {diffs['both_high_minus_other']['ci95'][1]:+.3f}] |")
    lines += ["", "## Spearman correlations of corrected raw metrics with latent residuals and conventional raw covariates", "", "| Metric | ENS resid_z | SLAE resid_z | D=ENS−SLAE | raw sidechain RMSF | Cα RMSF | RSA |", "|---|---:|---:|---:|---:|---:|---:|"]
    for k in METRICS:
        row = {"metric": k}
        cells = []
        for t in TARGETS:
            s = m[[k, t]].dropna()
            r = float(spearmanr(s[k], s[t]).statistic)
            row[t] = {"rho": r, "n": int(len(s))}
            cells.append(f"{r:+.3f} (n={len(s)})")
        summary["correlations"][k] = row
        lines.append("| " + k + " | " + " | ".join(cells) + " |")
    # per-protein chi2/chi3 amplitude & entropy means
    lines += ["", "## Per-protein means for χ2/χ3 amplitude and entropy (heterogeneity check)", "", "| Metric | Protein | ENS-only | SLAE-only | both-high | other |", "|---|---|---:|---:|---:|---:|"]
    summary["per_protein_means"] = {}
    for k in ["chi2_circvar_mean", "chi3_circvar_mean", "chi2_occ_entropy_mean", "chi3_occ_entropy_mean"]:
        pk = {}
        for chain in ["3dau_A", "7rsa_A", "2pu9_A"]:
            d = m[m.chain == chain]
            vals = {}
            for g in GROUPS:
                v = d.loc[d.group == g, k].dropna()
                vals[g] = None if len(v) == 0 else {"mean": float(v.mean()), "n": int(len(v))}
            pk[chain] = vals
            fmt = lambda g: "—" if vals[g] is None else f"{vals[g]['mean']:.3f} (n={vals[g]['n']})"
            lines.append(f"| {k} | {chain} | " + " | ".join(fmt(g) for g in ["ENS_only", "SLAE_only", "both_high", "other"]) + " |")
        summary["per_protein_means"][k] = pk
    lines += ["", "## Reading (keep Tier 0 boundaries)", "", "- **χ1 amplitude does not separate selectively:** ENS-only 0.169 vs SLAE-only 0.179 (difference +0.010, bootstrap CI spans zero); both-high highest 0.257. Corrects the earlier wrong claim of elevated χ1 width in SLAE-only.", "- **χ2/χ3 amplitude is higher in SLAE-only pooled, but modest, uncertain and heterogeneous.** χ2 circular variance SLAE-only 0.440 vs ENS-only 0.311 / other 0.317; both-high also high 0.444. Bootstrap CIs for SLAE-only−ENS-only and SLAE-only−other both include zero; per protein DHFR reverses (ENS 0.432 > SLAE 0.382) and RNase drives the pooled elevation. χ3 SLAE-only 0.722 vs ENS-only 0.470 / other 0.585 rests on n=9 vs n=4 and CIs include zero vs other. This is consistent with broader conformational width of longer side-chain torsions in some SLAE-only residues, not a confirmed group property.", "- **Occupancy evenness points in the same direction but is not independent confirmation.** SLAE-only has lower dominant occupancy / higher normalized entropy than ENS-only for χ2 (entropy 0.610 vs 0.464) and χ3 (0.859 vs 0.586, CI just excludes zero for this tiny-n comparison), while both-high is similarly high for χ2 (0.637). χ1 occupancy is similar across ENS-only/SLAE-only (entropy 0.317 vs 0.334). Occupancy and circular variance are computed from the same angles and are strongly coupled; treat as descriptive facets of the same raw fluctuation, not separate evidence.", "- **The raw torsions mostly track conventional flexibility/exposure, not the model residuals.** Corrected amplitude correlations with raw sidechain RMSF are +0.666/+0.549/+0.240 for χ1/χ2/χ3; with residual-z they are near zero (χ2: ENS −0.021, SLAE +0.141; χ3: ENS −0.176, SLAE +0.063). Occupancy-entropy residual correlations are also weak. Thus these metrics do not explain the cross-model residual ranking after conventional covariates and cannot rescue a claim that SLAE-only residuals are driven by torsional amplitude alone.", "- **Small n, missingness by residue type, pooled across three non-homologous proteins, in-sample thresholds.** χ2 available in only 13 ENS-only / 15 SLAE-only residues, χ3 in 4 / 9. Protein-level consistency is limited. No matched controls, no per-protein uncertainty, no mechanism or function claim. Next: matched-control reanalysis (rank 2) is essential before interpreting.", "", "Canonical corrected outputs: `raw_sidechain_rotamer_chi123.csv` (raw per-residue incl per-replica CV and occupancy fractions), `cross_model_disagreement_with_chi123.csv` (merged corrected table), `raw_sidechain_rotamer_chi123.provenance.json`, `sidechain_torsion_audit_summary.json`.", ""]
    (OUT / "sidechain_torsion_audit_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    (OUT / "sidechain_torsion_audit.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote sidechain_torsion_audit_summary.json and .md")


if __name__ == "__main__":
    main()
