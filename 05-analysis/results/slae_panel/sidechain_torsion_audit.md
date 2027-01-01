# Corrected raw side-chain torsional amplitude/occupancy audit (χ1/χ2/χ3)

Date: 2027-01-01. **Tier 0 exploratory, descriptive, in-sample.** Script: `05-analysis/scripts/audit_sidechain_torsions.py`; summary: `05-analysis/scripts/summarize_sidechain_torsions.py`. Source trajectories: ATLAS v2 raw `*_prod_R{1,2,3}_fit.xtc` for `3dau_A`, `7rsa_A`, `2pu9_A`; P100 frames at 1..100 ns; mdtraj 1.11.2 `compute_chi1/2/3`; per-replica per-residue circular variance `1-|mean_t exp(iθ_t)|`, averaged over R1–R3. Rotamer occupancy: staggered wells g+ [0,120), trans [120,240), g− [240,360); dominant occupancy=max well fraction; normalized entropy=−Σp ln p/ln3; mean over replicas. This file overwrites the pre-fix canonical values.

**Positive control:** recomputed χ1 per-replica circular variance matches corrected `conventional_covariates` R1–R3 (max abs diff 4.77e-07; float32 mdtraj precision) and merged mean matches corrected `chi1_circvar` (max abs diff 1.79e-07).

**Availability differs strongly by torsion** (only residues with the requisite atoms): χ1 341 residues (ENS-only 16, SLAE-only 17, both-high 17, other 291); χ2 247 (13/15/12/207); χ3 98 (4/9/5/80). χ3 group estimates rest on very small n (ENS-only 4, both-high 5).

## Amplitude: circular variance (higher = wider torsion distribution)

| Metric | Group | n | Mean | SD | Median |
|---|---|---:|---:|---:|---:|
| chi1_circvar_mean | ENS_only | 16 | 0.169 | 0.140 | 0.115 |
| chi1_circvar_mean | SLAE_only | 17 | 0.179 | 0.137 | 0.160 |
| chi1_circvar_mean | both_high | 17 | 0.257 | 0.174 | 0.280 |
| chi1_circvar_mean | other | 291 | 0.195 | 0.200 | 0.122 |
| chi2_circvar_mean | ENS_only | 13 | 0.311 | 0.316 | 0.174 |
| chi2_circvar_mean | SLAE_only | 15 | 0.440 | 0.276 | 0.455 |
| chi2_circvar_mean | both_high | 12 | 0.444 | 0.237 | 0.441 |
| chi2_circvar_mean | other | 207 | 0.317 | 0.277 | 0.238 |
| chi3_circvar_mean | ENS_only | 4 | 0.470 | 0.291 | 0.379 |
| chi3_circvar_mean | SLAE_only | 9 | 0.722 | 0.286 | 0.884 |
| chi3_circvar_mean | both_high | 5 | 0.590 | 0.191 | 0.492 |
| chi3_circvar_mean | other | 80 | 0.585 | 0.276 | 0.524 |

## Occupancy evenness: dominant occupancy and normalized entropy

| Metric | Group | n | Mean | SD | Median |
|---|---|---:|---:|---:|---:|
| chi1_dominant_occ_mean | ENS_only | 16 | 0.850 | 0.131 | 0.865 |
| chi1_dominant_occ_mean | SLAE_only | 17 | 0.860 | 0.117 | 0.893 |
| chi1_dominant_occ_mean | both_high | 17 | 0.811 | 0.129 | 0.767 |
| chi1_dominant_occ_mean | other | 291 | 0.848 | 0.153 | 0.887 |
| chi2_dominant_occ_mean | ENS_only | 13 | 0.751 | 0.204 | 0.817 |
| chi2_dominant_occ_mean | SLAE_only | 15 | 0.688 | 0.181 | 0.667 |
| chi2_dominant_occ_mean | both_high | 12 | 0.689 | 0.163 | 0.702 |
| chi2_dominant_occ_mean | other | 207 | 0.756 | 0.179 | 0.780 |
| chi3_dominant_occ_mean | ENS_only | 4 | 0.685 | 0.182 | 0.742 |
| chi3_dominant_occ_mean | SLAE_only | 9 | 0.519 | 0.130 | 0.457 |
| chi3_dominant_occ_mean | both_high | 5 | 0.601 | 0.105 | 0.610 |
| chi3_dominant_occ_mean | other | 80 | 0.609 | 0.166 | 0.612 |
| chi1_occ_entropy_mean | ENS_only | 16 | 0.317 | 0.225 | 0.283 |
| chi1_occ_entropy_mean | SLAE_only | 17 | 0.334 | 0.202 | 0.309 |
| chi1_occ_entropy_mean | both_high | 17 | 0.412 | 0.249 | 0.468 |
| chi1_occ_entropy_mean | other | 291 | 0.321 | 0.278 | 0.302 |
| chi2_occ_entropy_mean | ENS_only | 13 | 0.464 | 0.325 | 0.495 |
| chi2_occ_entropy_mean | SLAE_only | 15 | 0.610 | 0.304 | 0.615 |
| chi2_occ_entropy_mean | both_high | 12 | 0.637 | 0.257 | 0.682 |
| chi2_occ_entropy_mean | other | 207 | 0.485 | 0.295 | 0.527 |
| chi3_occ_entropy_mean | ENS_only | 4 | 0.586 | 0.276 | 0.506 |
| chi3_occ_entropy_mean | SLAE_only | 9 | 0.859 | 0.152 | 0.956 |
| chi3_occ_entropy_mean | both_high | 5 | 0.792 | 0.127 | 0.741 |
| chi3_occ_entropy_mean | other | 80 | 0.749 | 0.236 | 0.794 |

## Bootstrap differences (descriptive, percentile 95% CI, ignores protein clustering)

| Metric | SLAE-only − ENS-only | SLAE-only − other | both-high − other |
|---|---|---|---|
| chi1_circvar_mean | +0.010 [-0.081, +0.103] | -0.016 [-0.079, +0.055] | +0.062 [-0.019, +0.146] |
| chi2_circvar_mean | +0.129 [-0.093, +0.334] | +0.123 [-0.017, +0.263] | +0.127 [-0.004, +0.260] |
| chi3_circvar_mean | +0.252 [-0.068, +0.522] | +0.137 [-0.056, +0.310] | +0.005 [-0.140, +0.179] |
| chi1_dominant_occ_mean | +0.011 [-0.071, +0.094] | +0.012 [-0.047, +0.066] | -0.037 [-0.098, +0.026] |
| chi2_dominant_occ_mean | -0.063 [-0.199, +0.079] | -0.067 [-0.156, +0.025] | -0.067 [-0.158, +0.026] |
| chi3_dominant_occ_mean | -0.166 [-0.319, +0.022] | -0.090 [-0.172, +0.003] | -0.008 [-0.102, +0.077] |
| chi1_occ_entropy_mean | +0.018 [-0.124, +0.159] | +0.014 [-0.083, +0.113] | +0.091 [-0.029, +0.210] |
| chi2_occ_entropy_mean | +0.146 [-0.083, +0.371] | +0.125 [-0.034, +0.271] | +0.152 [-0.000, +0.288] |
| chi3_occ_entropy_mean | +0.273 [-0.001, +0.497] | +0.111 [-0.001, +0.212] | +0.043 [-0.064, +0.158] |

## Spearman correlations of corrected raw metrics with latent residuals and conventional raw covariates

| Metric | ENS resid_z | SLAE resid_z | D=ENS−SLAE | raw sidechain RMSF | Cα RMSF | RSA |
|---|---:|---:|---:|---:|---:|---:|
| chi1_circvar_mean | -0.000 (n=341) | +0.090 (n=341) | -0.054 (n=341) | +0.666 (n=341) | +0.462 (n=341) | +0.504 (n=341) |
| chi2_circvar_mean | -0.021 (n=247) | +0.141 (n=247) | -0.118 (n=247) | +0.549 (n=247) | +0.338 (n=247) | +0.425 (n=247) |
| chi3_circvar_mean | -0.176 (n=98) | +0.063 (n=98) | -0.170 (n=98) | +0.240 (n=98) | +0.162 (n=98) | +0.223 (n=98) |
| chi1_dominant_occ_mean | +0.014 (n=341) | -0.057 (n=341) | +0.043 (n=341) | -0.614 (n=341) | -0.462 (n=341) | -0.513 (n=341) |
| chi2_dominant_occ_mean | +0.075 (n=247) | -0.062 (n=247) | +0.113 (n=247) | -0.455 (n=247) | -0.345 (n=247) | -0.407 (n=247) |
| chi3_dominant_occ_mean | +0.189 (n=98) | -0.053 (n=98) | +0.173 (n=98) | -0.245 (n=98) | -0.163 (n=98) | -0.222 (n=98) |
| chi1_occ_entropy_mean | -0.007 (n=341) | +0.084 (n=341) | -0.060 (n=341) | +0.639 (n=341) | +0.484 (n=341) | +0.544 (n=341) |
| chi2_occ_entropy_mean | -0.064 (n=247) | +0.100 (n=247) | -0.128 (n=247) | +0.524 (n=247) | +0.378 (n=247) | +0.448 (n=247) |
| chi3_occ_entropy_mean | -0.198 (n=98) | +0.071 (n=98) | -0.193 (n=98) | +0.298 (n=98) | +0.193 (n=98) | +0.272 (n=98) |

## Per-protein means for χ2/χ3 amplitude and entropy (heterogeneity check)

| Metric | Protein | ENS-only | SLAE-only | both-high | other |
|---|---|---:|---:|---:|---:|
| chi2_circvar_mean | 3dau_A | 0.432 (n=7) | 0.382 (n=6) | 0.657 (n=3) | 0.286 (n=92) |
| chi2_circvar_mean | 7rsa_A | 0.122 (n=2) | 0.610 (n=5) | 0.407 (n=5) | 0.343 (n=55) |
| chi2_circvar_mean | 2pu9_A | 0.194 (n=4) | 0.312 (n=4) | 0.330 (n=4) | 0.339 (n=60) |
| chi3_circvar_mean | 3dau_A | — | 0.778 (n=4) | 0.492 (n=1) | 0.614 (n=31) |
| chi3_circvar_mean | 7rsa_A | 0.231 (n=1) | 0.379 (n=2) | 0.559 (n=2) | 0.578 (n=25) |
| chi3_circvar_mean | 2pu9_A | 0.549 (n=3) | 0.876 (n=3) | 0.670 (n=2) | 0.556 (n=24) |
| chi2_occ_entropy_mean | 3dau_A | 0.577 (n=7) | 0.502 (n=6) | 0.847 (n=3) | 0.438 (n=92) |
| chi2_occ_entropy_mean | 7rsa_A | 0.191 (n=2) | 0.795 (n=5) | 0.662 (n=5) | 0.517 (n=55) |
| chi2_occ_entropy_mean | 2pu9_A | 0.402 (n=4) | 0.540 (n=4) | 0.448 (n=4) | 0.526 (n=60) |
| chi3_occ_entropy_mean | 3dau_A | — | 0.867 (n=4) | 0.741 (n=1) | 0.756 (n=31) |
| chi3_occ_entropy_mean | 7rsa_A | 0.359 (n=1) | 0.722 (n=2) | 0.762 (n=2) | 0.754 (n=25) |
| chi3_occ_entropy_mean | 2pu9_A | 0.662 (n=3) | 0.941 (n=3) | 0.848 (n=2) | 0.734 (n=24) |

## Reading (keep Tier 0 boundaries)

- **χ1 amplitude does not separate selectively:** ENS-only 0.169 vs SLAE-only 0.179 (difference +0.010, bootstrap CI spans zero); both-high highest 0.257. Corrects the earlier wrong claim of elevated χ1 width in SLAE-only.
- **χ2/χ3 amplitude is higher in SLAE-only pooled, but modest, uncertain and heterogeneous.** χ2 circular variance SLAE-only 0.440 vs ENS-only 0.311 / other 0.317; both-high also high 0.444. Bootstrap CIs for SLAE-only−ENS-only and SLAE-only−other both include zero; per protein DHFR reverses (ENS 0.432 > SLAE 0.382) and RNase drives the pooled elevation. χ3 SLAE-only 0.722 vs ENS-only 0.470 / other 0.585 rests on n=9 vs n=4 and CIs include zero vs other. This is consistent with broader conformational width of longer side-chain torsions in some SLAE-only residues, not a confirmed group property.
- **Occupancy evenness points in the same direction but is not independent confirmation.** SLAE-only has lower dominant occupancy / higher normalized entropy than ENS-only for χ2 (entropy 0.610 vs 0.464) and χ3 (0.859 vs 0.586, CI just excludes zero for this tiny-n comparison), while both-high is similarly high for χ2 (0.637). χ1 occupancy is similar across ENS-only/SLAE-only (entropy 0.317 vs 0.334). Occupancy and circular variance are computed from the same angles and are strongly coupled; treat as descriptive facets of the same raw fluctuation, not separate evidence.
- **The raw torsions mostly track conventional flexibility/exposure, not the model residuals.** Corrected amplitude correlations with raw sidechain RMSF are +0.666/+0.549/+0.240 for χ1/χ2/χ3; with residual-z they are near zero (χ2: ENS −0.021, SLAE +0.141; χ3: ENS −0.176, SLAE +0.063). Occupancy-entropy residual correlations are also weak. Thus these metrics do not explain the cross-model residual ranking after conventional covariates and cannot rescue a claim that SLAE-only residuals are driven by torsional amplitude alone.
- **Small n, missingness by residue type, pooled across three non-homologous proteins, in-sample thresholds.** χ2 available in only 13 ENS-only / 15 SLAE-only residues, χ3 in 4 / 9. Protein-level consistency is limited. No matched controls, no per-protein uncertainty, no mechanism or function claim. Next: matched-control reanalysis (rank 2) is essential before interpreting.

Canonical corrected outputs: `raw_sidechain_rotamer_chi123.csv` (raw per-residue incl per-replica CV and occupancy fractions), `cross_model_disagreement_with_chi123.csv` (merged corrected table), `raw_sidechain_rotamer_chi123.provenance.json`, `sidechain_torsion_audit_summary.json`.
