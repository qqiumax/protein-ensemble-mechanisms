# Matched-control / covariate-adjusted reanalysis of ENS-only and SLAE-only groups

Date: 2027-01-01. **Tier 0 exploratory, in-sample, three discovery proteins only; not confirmatory.** Script `05-analysis/scripts/matched_control_reanalysis.py`; machine-readable output `matched_control_reanalysis.json`. Input is the corrected canonical per-residue table (`cross_model_disagreement_with_chi123.csv`); no superseded values used.

Methods: within-protein label permutation (B=20,000) for unadjusted raw differences; percentile bootstrap for mean differences; OLS with HC3 robust covariance for sequential covariate adjustment; 1:1 nearest-neighbour matching with replacement from `other` within same protein and exact residue type, plus comparison with the mean of all same-protein same-residue-type `other` controls. Paired bootstrap CIs resample target pairs. No multiple-testing correction; small n; descriptive only.

## A. Raw group signatures: unadjusted and adjusted

| Group | Signature | Group mean (n) | other mean (n) | Unadjusted diff [95% bootstrap CI] | Within-protein perm p | Adjusted OLS beta [95% HC3 CI], p |
|---|---|---:|---:|---:|---:|---|
| ENS_only | sidechain_heavy_RMSF_A | 1.284 (18) | 1.402 (322) | -0.118 [-0.347, +0.122] | 0.5333 | -0.068 [-0.161, +0.026], p=0.156 |
| ENS_only | rsa_median | 0.355 (18) | 0.298 (336) | +0.056 [-0.060, +0.175] | 0.3498 | +0.065 [-0.016, +0.147], p=0.117 |
| ENS_only | CA_RMSF_A | 0.825 (18) | 0.928 (336) | -0.103 [-0.246, +0.055] | 0.4427 | +0.019 [-0.049, +0.087], p=0.580 |
| SLAE_only | sidechain_heavy_RMSF_A | 1.643 (18) | 1.402 (322) | +0.242 [-0.087, +0.625] | 0.2111 | +0.122 [-0.026, +0.270], p=0.105 |
| SLAE_only | rsa_median | 0.381 (19) | 0.298 (336) | +0.082 [-0.009, +0.172] | 0.1603 | +0.001 [-0.074, +0.075], p=0.988 |
| SLAE_only | CA_RMSF_A | 0.884 (19) | 0.928 (336) | -0.044 [-0.203, +0.123] | 0.7537 | -0.124 [-0.234, -0.014], p=0.028 |
- **Charged residues (D/E/K/R) ENS_only:** 5/18 = 27.8% vs other 77/336 = 22.9%; Fisher OR 1.29, two-sided p=0.5775; within-protein permutation p=0.7749 (uncorrected, exploratory).
- **Charged residues (D/E/K/R) SLAE_only:** 9/19 = 47.4% vs other 77/336 = 22.9%; Fisher OR 3.03, two-sided p=0.0249; within-protein permutation p=0.0262 (uncorrected, exploratory).
- **Charged residues (D/E/K/R) both_high:** 5/20 = 25.0% vs other 77/336 = 22.9%; Fisher OR 1.12, two-sided p=0.7884; within-protein permutation p=1.0000 (uncorrected, exploratory).
- **Terminal proximity:** all 6 terminal residues (first/last of each chain) are in `other`; 37 ENS-only/SLAE-only residues are all non-terminal. Termini therefore do not confound the selective groups, but this is in-sample structure of threshold groups.

### A2. Nearest-neighbour matched controls for raw signatures

Match is 1:1 with replacement from `other`, same protein and exact residue type, nearest on the two *other* conventional covariates (not on the outcome).

| Group | Outcome | Matching covariates | n pairs | Mean paired diff [95% bootstrap CI] | Target / matched-control means | Absolute SMD before -> after |
|---|---|---|---:|---:|---:|---|
| ENS_only | sidechain_heavy_RMSF_A | rsa_median + CA_RMSF_A | 18 (18 same protein) | +0.028 [-0.093, +0.160] | 1.284 / 1.256 | rsa_median: 0.23->0.06; CA_RMSF_A: 0.17->0.09 |
| ENS_only | rsa_median | sidechain_heavy_RMSF_A + CA_RMSF_A | 18 (18 same protein) | -0.003 [-0.081, +0.088] | 0.355 / 0.357 | sidechain_heavy_RMSF_A: 0.15->0.05; CA_RMSF_A: 0.17->0.02 |
| ENS_only | CA_RMSF_A | sidechain_heavy_RMSF_A + rsa_median | 18 (18 same protein) | -0.010 [-0.093, +0.086] | 0.825 / 0.836 | sidechain_heavy_RMSF_A: 0.15->0.10; rsa_median: 0.23->0.13 |
| SLAE_only | sidechain_heavy_RMSF_A | rsa_median + CA_RMSF_A | 18 (18 same protein) | +0.311 [+0.068, +0.602] | 1.643 / 1.332 | rsa_median: 0.41->0.08; CA_RMSF_A: 0.09->0.08 |
| SLAE_only | rsa_median | sidechain_heavy_RMSF_A + CA_RMSF_A | 19 (19 same protein) | +0.010 [-0.076, +0.092] | 0.381 / 0.370 | sidechain_heavy_RMSF_A: 0.30->0.24; CA_RMSF_A: 0.07->0.13 |
| SLAE_only | CA_RMSF_A | sidechain_heavy_RMSF_A + rsa_median | 19 (19 same protein) | -0.010 [-0.158, +0.143] | 0.884 / 0.894 | sidechain_heavy_RMSF_A: 0.30->0.19; rsa_median: 0.33->0.02 |

All-target vs mean of all same-protein same-residue-type `other` controls (sensitivity; no covariate selection):
- ENS_only, sidechain_heavy_RMSF_A: mean diff -0.145 [-0.343, +0.044], n=18, median 8 controls/target.
- ENS_only, rsa_median: mean diff +0.025 [-0.059, +0.106], n=18, median 8 controls/target.
- ENS_only, CA_RMSF_A: mean diff -0.118 [-0.236, -0.004], n=18, median 8 controls/target.
- SLAE_only, sidechain_heavy_RMSF_A: mean diff +0.204 [-0.074, +0.557], n=18, median 7 controls/target.
- SLAE_only, rsa_median: mean diff +0.035 [-0.037, +0.109], n=19, median 7 controls/target.
- SLAE_only, CA_RMSF_A: mean diff -0.008 [-0.151, +0.136], n=19, median 7 controls/target.

## B. Corrected torsion amplitude/occupancy: sequential covariate-adjusted models

OLS coefficients are adjusted mean differences vs `other` on the raw 0–1 scale, HC3 robust CIs/p. The key question is whether positive SLAE-only coefficients survive conventional adjustment, especially raw sidechain-heavy RMSF (M3). χ1 outcomes omit M4 because χ1 amplitude is the outcome itself.

### chi1_circvar (n=341; group n: other=291, ENS_only=16, SLAE_only=17, both_high=17)

| Model | R² | SLAE-only beta [95% HC3 CI], p | ENS-only beta [95% HC3 CI], p | both-high beta [95% HC3 CI], p |
|---|---:|---|---|---|
| M0 protein only | 0.025 | -0.018 [-0.087, +0.050], p=0.600 | -0.021 [-0.095, +0.052], p=0.569 | +0.055 [-0.037, +0.147], p=0.243 |
| M1 + residue type | 0.292 | -0.037 [-0.104, +0.029], p=0.272 | -0.036 [-0.101, +0.029], p=0.278 | +0.033 [-0.052, +0.119], p=0.444 |
| M2 + RSA + CA RMSF | 0.428 | -0.037 [-0.105, +0.031], p=0.285 | -0.031 [-0.092, +0.030], p=0.321 | +0.029 [-0.041, +0.098], p=0.419 |
| M3 + sidechain RMSF | 0.579 | -0.076 [-0.135, -0.017], p=0.012 | -0.017 [-0.070, +0.036], p=0.537 | -0.016 [-0.088, +0.056], p=0.657 |

### chi1_occ_entropy_mean (n=341; group n: other=291, ENS_only=16, SLAE_only=17, both_high=17)

| Model | R² | SLAE-only beta [95% HC3 CI], p | ENS-only beta [95% HC3 CI], p | both-high beta [95% HC3 CI], p |
|---|---:|---|---|---|
| M0 protein only | 0.015 | +0.011 [-0.091, +0.113], p=0.832 | +0.000 [-0.119, +0.120], p=0.995 | +0.084 [-0.046, +0.214], p=0.205 |
| M1 + residue type | 0.293 | -0.031 [-0.136, +0.075], p=0.566 | -0.033 [-0.136, +0.069], p=0.523 | +0.065 [-0.053, +0.183], p=0.282 |
| M2 + RSA + CA RMSF | 0.436 | -0.033 [-0.138, +0.071], p=0.529 | -0.029 [-0.117, +0.059], p=0.517 | +0.056 [-0.040, +0.151], p=0.255 |
| M3 + sidechain RMSF | 0.597 | -0.090 [-0.181, +0.002], p=0.056 | -0.008 [-0.091, +0.075], p=0.843 | -0.010 [-0.113, +0.094], p=0.856 |

### chi2_circvar_mean (n=247; group n: other=207, ENS_only=13, SLAE_only=15, both_high=12)

| Model | R² | SLAE-only beta [95% HC3 CI], p | ENS-only beta [95% HC3 CI], p | both-high beta [95% HC3 CI], p |
|---|---:|---|---|---|
| M0 protein only | 0.023 | +0.120 [-0.028, +0.268], p=0.111 | -0.002 [-0.189, +0.185], p=0.987 | +0.120 [-0.033, +0.272], p=0.123 |
| M1 + residue type | 0.516 | +0.102 [+0.004, +0.200], p=0.042 | -0.040 [-0.168, +0.087], p=0.534 | +0.033 [-0.101, +0.167], p=0.632 |
| M2 + RSA + CA RMSF | 0.606 | +0.092 [+0.009, +0.176], p=0.030 | -0.045 [-0.148, +0.058], p=0.392 | +0.031 [-0.072, +0.135], p=0.556 |
| M3 + sidechain RMSF | 0.697 | +0.043 [-0.035, +0.121], p=0.280 | -0.037 [-0.133, +0.058], p=0.444 | -0.020 [-0.138, +0.098], p=0.743 |
| M4 + chi1 circvar | 0.698 | +0.051 [-0.030, +0.132], p=0.216 | -0.035 [-0.131, +0.061], p=0.472 | -0.016 [-0.130, +0.099], p=0.791 |

### chi2_occ_entropy_mean (n=247; group n: other=207, ENS_only=13, SLAE_only=15, both_high=12)

| Model | R² | SLAE-only beta [95% HC3 CI], p | ENS-only beta [95% HC3 CI], p | both-high beta [95% HC3 CI], p |
|---|---:|---|---|---|
| M0 protein only | 0.032 | +0.122 [-0.039, +0.283], p=0.138 | -0.014 [-0.212, +0.183], p=0.887 | +0.140 [-0.028, +0.307], p=0.101 |
| M1 + residue type | 0.372 | +0.094 [-0.022, +0.210], p=0.114 | -0.048 [-0.230, +0.134], p=0.604 | +0.055 [-0.065, +0.174], p=0.369 |
| M2 + RSA + CA RMSF | 0.479 | +0.086 [-0.020, +0.192], p=0.114 | -0.050 [-0.201, +0.101], p=0.514 | +0.055 [-0.053, +0.164], p=0.317 |
| M3 + sidechain RMSF | 0.570 | +0.033 [-0.060, +0.126], p=0.483 | -0.042 [-0.187, +0.103], p=0.567 | +0.001 [-0.133, +0.136], p=0.983 |
| M4 + chi1 circvar | 0.572 | +0.043 [-0.054, +0.139], p=0.384 | -0.040 [-0.183, +0.104], p=0.589 | +0.007 [-0.125, +0.139], p=0.920 |

### chi3_circvar_mean (n=98; group n: other=80, ENS_only=4, SLAE_only=9, both_high=5)

| Model | R² | SLAE-only beta [95% HC3 CI], p | ENS-only beta [95% HC3 CI], p | both-high beta [95% HC3 CI], p |
|---|---:|---|---|---|
| M0 protein only | 0.040 | +0.132 [-0.073, +0.336], p=0.207 | -0.109 [-0.440, +0.222], p=0.519 | +0.013 [-0.190, +0.217], p=0.900 |
| M1 + residue type | 0.645 | +0.030 [-0.164, +0.223], p=0.763 | -0.029 [-0.187, +0.128], p=0.715 | -0.026 [-0.152, +0.100], p=0.682 |
| M2 + RSA + CA RMSF | 0.674 | +0.024 [-0.168, +0.215], p=0.809 | -0.028 [-0.189, +0.134], p=0.736 | -0.034 [-0.185, +0.118], p=0.662 |
| M3 + sidechain RMSF | 0.724 | -0.021 [-0.183, +0.141], p=0.803 | -0.036 [-0.205, +0.133], p=0.675 | -0.051 [-0.224, +0.122], p=0.563 |
| M4 + chi1 circvar | 0.743 | +0.008 [-0.154, +0.170], p=0.926 | -0.023 [-0.178, +0.133], p=0.774 | -0.048 [-0.202, +0.107], p=0.548 |

### chi3_occ_entropy_mean (n=98; group n: other=80, ENS_only=4, SLAE_only=9, both_high=5)

| Model | R² | SLAE-only beta [95% HC3 CI], p | ENS-only beta [95% HC3 CI], p | both-high beta [95% HC3 CI], p |
|---|---:|---|---|---|
| M0 protein only | 0.045 | +0.109 [-0.009, +0.226], p=0.069 | -0.165 [-0.483, +0.154], p=0.310 | +0.045 [-0.091, +0.181], p=0.517 |
| M1 + residue type | 0.396 | +0.051 [-0.081, +0.183], p=0.452 | -0.102 [-0.294, +0.090], p=0.299 | +0.029 [-0.095, +0.154], p=0.645 |
| M2 + RSA + CA RMSF | 0.477 | +0.042 [-0.091, +0.175], p=0.534 | -0.100 [-0.239, +0.040], p=0.161 | +0.019 [-0.143, +0.181], p=0.819 |
| M3 + sidechain RMSF | 0.593 | -0.014 [-0.102, +0.075], p=0.763 | -0.110 [-0.274, +0.053], p=0.186 | -0.003 [-0.211, +0.205], p=0.979 |
| M4 + chi1 circvar | 0.624 | +0.017 [-0.070, +0.104], p=0.704 | -0.096 [-0.215, +0.024], p=0.116 | +0.001 [-0.188, +0.190], p=0.992 |

Reading of sequential models: χ2 amplitude in SLAE-only is nominally higher after residue type/exposure adjustment (M1/M2) but the coefficient drops by roughly half and its CI crosses zero once raw sidechain-heavy RMSF is added (M3); χ2 entropy and both χ3 outcomes are already compatible with zero after residue-type adjustment or earlier. χ1 amplitude/entropy show no positive selective effect (if anything SLAE-only χ1 amplitude is lower after sidechain RMSF adjustment).

## C. Corrected torsion outcomes: matched-control sensitivity

Primary matching: 1:1 nearest-neighbour with replacement from `other`, same protein and exact residue type, on raw sidechain-heavy RMSF + RSA + CA RMSF + χ1 circular variance. Tight sensitivity: same but nearest on raw sidechain-heavy RMSF alone. Paired bootstrap CIs resample target residues; they do not capture matching/control uncertainty.

| Group | Outcome | Matching | n pairs | Mean paired diff [95% bootstrap CI] | Target / matched-control raw sidechain RMSF | SMD after matching (sidechain, RSA, CA, χ1) |
|---|---|---|---:|---:|---:|---|
| ENS_only | chi2_circvar_mean | primary_NN4 | 13 | -0.029 [-0.221, +0.128] | 1.284 / 1.233 | sidechain 0.06, RSA 0.03, CA 0.06, chi1 0.07 |
| ENS_only | chi2_circvar_mean | tight_sidechain_only | 13 | -0.040 [-0.146, +0.059] | 1.284 / 1.329 | sidechain 0.06 |
| ENS_only | chi2_occ_entropy_mean | primary_NN4 | 13 | -0.043 [-0.246, +0.148] | 1.284 / 1.233 | sidechain 0.06, RSA 0.03, CA 0.06, chi1 0.07 |
| ENS_only | chi2_occ_entropy_mean | tight_sidechain_only | 13 | -0.072 [-0.217, +0.090] | 1.284 / 1.329 | sidechain 0.06 |
| ENS_only | chi3_circvar_mean | primary_NN4 | 4 | -0.092 [-0.293, +0.077] | 1.720 / 1.703 | sidechain 0.02, RSA 0.14, CA 0.06, chi1 0.65 |
| ENS_only | chi3_circvar_mean | tight_sidechain_only | 4 | -0.094 [-0.294, +0.077] | 1.720 / 1.774 | sidechain 0.06 |
| ENS_only | chi3_occ_entropy_mean | primary_NN4 | 4 | -0.150 [-0.270, -0.048] | 1.720 / 1.703 | sidechain 0.02, RSA 0.14, CA 0.06, chi1 0.65 |
| ENS_only | chi3_occ_entropy_mean | tight_sidechain_only | 4 | -0.145 [-0.270, -0.038] | 1.720 / 1.774 | sidechain 0.06 |
| SLAE_only | chi2_circvar_mean | primary_NN4 | 15 | +0.162 [+0.051, +0.278] | 1.793 / 1.568 | sidechain 0.28, RSA 0.00, CA 0.03, chi1 0.02 |
| SLAE_only | chi2_circvar_mean | tight_sidechain_only | 15 | +0.160 [+0.047, +0.277] | 1.793 / 1.561 | sidechain 0.29 |
| SLAE_only | chi2_occ_entropy_mean | primary_NN4 | 15 | +0.169 [+0.053, +0.292] | 1.793 / 1.568 | sidechain 0.28, RSA 0.00, CA 0.03, chi1 0.02 |
| SLAE_only | chi2_occ_entropy_mean | tight_sidechain_only | 15 | +0.167 [+0.014, +0.324] | 1.793 / 1.561 | sidechain 0.29 |
| SLAE_only | chi3_circvar_mean | primary_NN4 | 9 | +0.039 [-0.179, +0.283] | 1.938 / 1.702 | sidechain 0.26, RSA 0.01, CA 0.12, chi1 0.00 |
| SLAE_only | chi3_circvar_mean | tight_sidechain_only | 9 | +0.020 [-0.217, +0.273] | 1.938 / 1.607 | sidechain 0.37 |
| SLAE_only | chi3_occ_entropy_mean | primary_NN4 | 9 | +0.062 [-0.099, +0.266] | 1.938 / 1.702 | sidechain 0.26, RSA 0.01, CA 0.12, chi1 0.00 |
| SLAE_only | chi3_occ_entropy_mean | tight_sidechain_only | 9 | +0.049 [-0.129, +0.255] | 1.938 / 1.607 | sidechain 0.37 |

Note: even the tight sidechain-only matches leave SLAE-only targets about 0.23 Å more mobile than their matched controls, showing incomplete overlap on raw mobility; matched differences therefore cannot be read as 'beyond conventional mobility'. This is why the covariate-adjusted M3 model is the stricter test of incremental information.

## D. Bottom line (Tier 0 exploratory)

1. **Raw signatures do not show strong, robust differences from `other` once conventional composition/exposure/backbone flexibility are considered.** Unadjusted pooled differences are modest and within-protein permutation p values are all >0.15. OLS adjusted: SLAE-only raw sidechain-heavy RMSF +0.122 Å HC3 CI [−0.026,+0.270] p=.105; ENS-only −0.068 [−0.161,+0.026] p=.156; RSA differences collapse for SLAE-only (+0.001) and are not significant for ENS-only (+0.065 p=.117); CA RMSF ENS-only +0.019 CI crosses zero. For SLAE-only CA RMSF the adjusted coefficient is negative (−0.124 Å [−0.234,−0.014], p=.028) while the unadjusted raw difference is null; this conditional association is post-hoc/suppressor-like and exploratory. Matching gives a larger SLAE-only sidechain RMSF difference (+0.311 Å [0.068,0.602]) than model adjustment while all-same-type-control difference is +0.204 Å [−0.074,+0.557]; the direction is suggestive but estimator-dependent, not a robust confirmed group signature.
2. **The one composition signal is SLAE-only enrichment of charged residues:** 9/19 (47.4%) vs 77/336 (22.9%) other, Fisher OR 3.03 p=.0249, within-protein permutation p=.0262 (uncorrected; small n). ENS-only 5/18 (27.8%) vs other is not enriched (p=.58). Both groups are entirely non-terminal, so terminal proximity is not a confounder but also cannot explain selectivity.
3. **χ2/χ3 torsion differences are largely explained by conventional covariates.** Matched controls reproduce pooled SLAE-only higher χ2 amplitude/entropy (+0.16 amplitude, +0.17 entropy; CIs exclude zero) and exact same-type controls are similar (+0.14/+0.15), but matching is incomplete on raw mobility (targets ~0.23 Å more mobile). In the sequential OLS, adding raw sidechain-heavy RMSF halves the χ2 amplitude coefficient from +0.120 to +0.043 (CI [−0.035,+0.121], p=.28) and χ2 entropy from +0.122 to +0.033 (CI [−0.060,+0.126]); both-high loses its χ2 excess. χ3 SLAE-only differences vanish after residue-type adjustment already (amplitude +0.030 CI [−0.164,+0.223]; entropy +0.051 CI [−0.081,+0.183]) and matched CIs include zero. ENS-only shows no positive torsion excess (some negative point estimates for χ3 entropy, tiny n).
4. **Verdict:** the weak pooled longer-torsion width/occupancy signal in SLAE-only is not established beyond residue type/protein/exposure/backbone mobility/χ1. The matched result is compatible with a residual χ2 amplitude/occupancy difference not captured by our nearest controls, but covariate-adjusted analysis attributes most of it to conventional raw sidechain mobility. This is a hypothesis for prospective matched or perturbation tests, not a mechanism. Raw torsions remain Tier 0 descriptive; do not write them as confirmed phenotype of SLAE-only.
5. Next priorities: higher-order backbone geometry/artefact checks for ENS-only; systematic H-bond/contact proxy group comparison for SLAE-only; external coverage; protocol freeze. No new claims beyond exploratory.

Canonical outputs: `matched_control_reanalysis.json` (all estimates), this Markdown summary, script `05-analysis/scripts/matched_control_reanalysis.py`.
