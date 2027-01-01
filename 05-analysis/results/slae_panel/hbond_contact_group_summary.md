# Systematic raw backbone H-bond / side-chain polar-contact / packing-contact profiles by corrected group

Date: 2027-01-01. **Tier 0 exploratory, in-sample three discovery proteins only; not confirmatory.** Raw metrics: `05-analysis/scripts/audit_hbond_contact_profiles.py` -> `hbond_contact_group_profiles.csv`/`.provenance.json`; summary: `05-analysis/scripts/summarize_hbond_contact_profiles.py`.

All metrics are heavy-atom geometric proxies on P100 frames (1..100 ns nearest saved frames), per replica, averaged over R1–R3. **No hydrogens, no angle criterion, no protonation/direction assignment**; they can include non-H-bond polar proximity and bifurcated/covalent-geometry contacts. Definitions: **BB** backbone N(non-PRO)–O proxy ≤3.5 Å with |i−j|≥2, degree = mean number of such contacts involving the residue as donor N and/or acceptor O; **SCPOL** side-chain N/O atom of residue i within 3.5 Å of any protein N/O atom of a different residue j≠i, count distinct partners (available only for 212 residues with side-chain N/O); **PACK** mdtraj `compute_contacts(scheme='sidechain-heavy', contacts='all')` closest side-chain heavy-atom distance ≤4.5 Å, residue pairs |i−j|≥3 (available for 377 non-Gly residues).

**Positive QC:** DHFR backbone pair occupancies on P100 reproduce the earlier all-saved-frame distance proxies closely: Ile14 N→Thr123 O 0.963 vs 0.968; Arg158 N→Gln108 O 0.950 vs 0.941; Gly121 N→Val119 O 0.370 vs 0.392. The systematic metrics are new proxies, not identical to the earlier top-residue directional donor–acceptor list.

## 1. Group means and unadjusted differences vs other

| Metric | ENS-only mean (n) | SLAE-only mean (n) | both-high mean (n) | other mean (n) |
|---|---:|---:|---:|---:|
| bb_donor_degree_mean | 0.854 (18) | 0.725 (19) | 0.527 (20) | 0.877 (336) |
| bb_acceptor_degree_mean | 1.140 (18) | 0.699 (19) | 0.715 (20) | 0.852 (336) |
| bb_degree_total_mean | 1.994 (18) | 1.425 (19) | 1.242 (20) | 1.729 (336) |
| bb_donor_occ_any | 0.626 (18) | 0.498 (19) | 0.408 (20) | 0.634 (336) |
| bb_acceptor_occ_any | 0.644 (18) | 0.469 (19) | 0.427 (20) | 0.569 (336) |
| sc_polar_partner_count_mean | 0.825 (9) | 0.648 (15) | 1.030 (14) | 0.838 (174) |
| sc_polar_any_occ | 0.525 (9) | 0.439 (15) | 0.584 (14) | 0.568 (174) |
| sc_polar_partner_max_occ | 0.440 (9) | 0.340 (15) | 0.475 (14) | 0.485 (174) |
| sc_polar_persistent_partners_ge50 | 0.630 (9) | 0.356 (15) | 0.643 (14) | 0.684 (174) |
| sc_pack_partner_count_mean | 2.291 (18) | 1.857 (18) | 1.981 (19) | 2.784 (322) |
| sc_pack_any_occ | 0.700 (18) | 0.839 (18) | 0.723 (19) | 0.840 (322) |
| sc_pack_partner_max_occ | 0.669 (18) | 0.755 (18) | 0.643 (19) | 0.795 (322) |
| sc_pack_persistent_partners_ge50 | 2.315 (18) | 1.741 (18) | 1.912 (19) | 2.870 (322) |

### Unadjusted differences vs `other` for primary metrics (bootstrap 95% CI; within-protein permutation p)

| Metric | ENS-only diff [CI], perm p | SLAE-only diff [CI], perm p | both-high diff [CI], perm p |
|---|---|---|---|
| bb_degree_total_mean | +0.265 [-0.086, +0.624], p=0.335 | -0.304 [-0.839, +0.280], p=0.261 | -0.486 [-0.981, +0.043], p=0.079 |
| bb_donor_occ_any | -0.007 [-0.212, +0.190], p=0.939 | -0.136 [-0.338, +0.067], p=0.155 | -0.225 [-0.395, -0.047], p=0.013 |
| bb_acceptor_occ_any | +0.075 [-0.126, +0.262], p=0.461 | -0.100 [-0.277, +0.080], p=0.305 | -0.143 [-0.322, +0.046], p=0.132 |
| sc_polar_partner_count_mean | -0.013 [-0.422, +0.402], p=0.954 | -0.190 [-0.506, +0.174], p=0.278 | +0.192 [-0.216, +0.647], p=0.300 |
| sc_polar_persistent_partners_ge50 | -0.054 [-0.437, +0.354], p=0.856 | -0.328 [-0.625, +0.023], p=0.094 | -0.041 [-0.463, +0.457], p=0.825 |
| sc_pack_partner_count_mean | -0.493 [-1.476, +0.537], p=0.301 | -0.926 [-1.480, -0.305], p=0.043 | -0.803 [-1.504, -0.064], p=0.070 |
| sc_pack_persistent_partners_ge50 | -0.555 [-1.594, +0.571], p=0.295 | -1.129 [-1.769, -0.399], p=0.026 | -0.957 [-1.734, -0.122], p=0.052 |

## 2. Covariate-adjusted OLS (HC3): group coefficient vs other

Model for each metric: metric ~ group + protein FE + residue-type FE + RSA + Cα RMSF + raw sidechain-heavy RMSF (complete cases; side-chain RMSF missing for 16 residues, mostly Gly). Coefficients are adjusted mean differences on the metric's raw scale. HC3 descriptive CIs/p; no multiplicity correction.

| Metric | n | R² | ENS-only beta [95% CI], p | SLAE-only beta [95% CI], p | both-high beta [95% CI], p |
|---|---:|---:|---|---|---|
| bb_donor_degree_mean | 377 | 0.319 | +0.035 [-0.286, +0.355], p=0.831 | -0.174 [-0.516, +0.168], p=0.317 | -0.359 [-0.628, -0.090], p=0.009 |
| bb_acceptor_degree_mean | 377 | 0.211 | +0.394 [-0.114, +0.902], p=0.129 | -0.129 [-0.480, +0.222], p=0.471 | -0.075 [-0.450, +0.300], p=0.696 |
| bb_degree_total_mean | 377 | 0.341 | +0.429 [+0.024, +0.834], p=0.038 | -0.304 [-0.815, +0.208], p=0.245 | -0.434 [-0.917, +0.049], p=0.078 |
| bb_donor_occ_any | 377 | 0.368 | +0.018 [-0.169, +0.204], p=0.853 | -0.140 [-0.359, +0.079], p=0.211 | -0.223 [-0.384, -0.062], p=0.007 |
| bb_acceptor_occ_any | 377 | 0.241 | +0.111 [-0.120, +0.342], p=0.348 | -0.085 [-0.263, +0.093], p=0.348 | -0.103 [-0.292, +0.086], p=0.286 |
| sc_polar_partner_count_mean | 212 | 0.501 | -0.004 [-0.236, +0.228], p=0.972 | -0.054 [-0.341, +0.232], p=0.711 | +0.264 [-0.108, +0.636], p=0.164 |
| sc_polar_any_occ | 212 | 0.491 | -0.035 [-0.170, +0.100], p=0.610 | -0.063 [-0.201, +0.074], p=0.368 | +0.047 [-0.073, +0.166], p=0.441 |
| sc_polar_partner_max_occ | 212 | 0.460 | -0.044 [-0.165, +0.078], p=0.483 | -0.072 [-0.197, +0.054], p=0.265 | +0.040 [-0.094, +0.173], p=0.561 |
| sc_polar_persistent_partners_ge50 | 212 | 0.405 | -0.063 [-0.356, +0.230], p=0.672 | -0.165 [-0.434, +0.104], p=0.229 | +0.071 [-0.406, +0.548], p=0.770 |
| sc_pack_partner_count_mean | 377 | 0.862 | -0.067 [-0.331, +0.197], p=0.618 | +0.010 [-0.302, +0.323], p=0.948 | +0.078 [-0.276, +0.433], p=0.666 |
| sc_pack_any_occ | 377 | 0.656 | -0.071 [-0.167, +0.025], p=0.147 | +0.059 [-0.033, +0.151], p=0.211 | -0.059 [-0.128, +0.010], p=0.093 |
| sc_pack_partner_max_occ | 377 | 0.689 | -0.061 [-0.154, +0.031], p=0.194 | +0.038 [-0.061, +0.137], p=0.449 | -0.078 [-0.144, -0.012], p=0.021 |
| sc_pack_persistent_partners_ge50 | 377 | 0.831 | -0.092 [-0.430, +0.246], p=0.594 | -0.087 [-0.522, +0.347], p=0.693 | +0.038 [-0.395, +0.471], p=0.863 |

Sensitivity for `bb_degree_total_mean` without sidechain RMSF covariate, all n=393: ENS-only +0.428 [+0.025, +0.830] p=0.037; SLAE-only -0.335 [-0.818, +0.149] p=0.175; both-high -0.453 [-0.906, -0.001] p=0.049.

## 3. Nearest-neighbour matched controls from `other` (same protein, exact residue type)

Primary matched sensitivity for key metrics. Paired bootstrap CIs resample target pairs; matching/control uncertainty not included. SMD after = |target mean − matched-control mean| / other SD for raw sidechain RMSF (balance check).

| Metric | Group | n pairs | Mean paired diff [95% bootstrap CI] | Positive pairs | Target / matched-control mean | SMD after on raw sidechain RMSF |
|---|---|---:|---:|---:|---:|---:|
| bb_degree_total_mean | ENS_only | 18 | +0.877 [+0.327, +1.394] | 13/18 | 1.994 / 1.116 | n/a |
| bb_degree_total_mean | SLAE_only | 19 | -0.157 [-0.752, +0.506] | 9/19 | 1.425 / 1.581 | n/a |
| bb_degree_total_mean | both_high | 20 | -0.555 [-1.174, +0.024] | 8/20 | 1.242 / 1.798 | n/a |
| sc_polar_partner_count_mean | ENS_only | 9 | +0.226 [-0.041, +0.518] | 6/9 | 0.825 / 0.599 | 0.14 |
| sc_polar_partner_count_mean | SLAE_only | 15 | -0.349 [-0.719, +0.042] | 5/15 | 0.648 / 0.997 | 0.37 |
| sc_polar_partner_count_mean | both_high | 14 | +0.264 [-0.115, +0.648] | 10/14 | 1.030 / 0.767 | 0.04 |
| sc_polar_persistent_partners_ge50 | ENS_only | 9 | +0.222 [-0.037, +0.519] | 3/9 | 0.630 / 0.407 | 0.14 |
| sc_polar_persistent_partners_ge50 | SLAE_only | 15 | -0.533 [-1.089, -0.022] | 2/15 | 0.356 / 0.889 | 0.37 |
| sc_polar_persistent_partners_ge50 | both_high | 14 | +0.048 [-0.476, +0.500] | 6/14 | 0.643 / 0.595 | 0.04 |
| sc_pack_partner_count_mean | ENS_only | 18 | +0.321 [-0.001, +0.651] | 11/18 | 2.291 / 1.970 | 0.06 |
| sc_pack_partner_count_mean | SLAE_only | 18 | +0.225 [-0.151, +0.577] | 12/18 | 1.857 / 1.632 | 0.34 |
| sc_pack_partner_count_mean | both_high | 19 | +0.114 [-0.279, +0.541] | 11/19 | 1.981 / 1.866 | 0.00 |
| sc_pack_persistent_partners_ge50 | ENS_only | 18 | +0.500 [+0.093, +0.926] | 9/18 | 2.315 / 1.815 | 0.06 |
| sc_pack_persistent_partners_ge50 | SLAE_only | 18 | +0.148 [-0.333, +0.611] | 10/18 | 1.741 / 1.593 | 0.34 |
| sc_pack_persistent_partners_ge50 | both_high | 19 | +0.211 [-0.246, +0.702] | 6/19 | 1.912 / 1.702 | 0.00 |

**ENS-only backbone H-bond proxy degree:** matched positive in 13/18 pairs; per-protein matched mean differences 2pu9_A +0.249, 3dau_A +0.580, 7rsa_A +1.693. All same-protein same-type `other` controls sensitivity: mean difference +0.508 [+0.042, +0.949].

## 4. Spearman correlations of primary raw metrics with conventional covariates and model residuals

| Metric | RSA | Cα RMSF | raw sidechain RMSF | ENS resid_z | SLAE resid_z |
|---|---:|---:|---:|---:|---:|
| bb_degree_total_mean | -0.352 (n=393) | -0.436 (n=393) | -0.339 (n=377) | -0.029 (n=393) | -0.052 (n=393) |
| sc_polar_partner_count_mean | -0.531 (n=212) | -0.254 (n=212) | -0.391 (n=212) | +0.125 (n=212) | +0.039 (n=212) |
| sc_pack_partner_count_mean | -0.877 (n=377) | -0.606 (n=377) | -0.635 (n=377) | +0.002 (n=377) | -0.089 (n=377) |

## 5. Reading (Tier 0 exploratory)

1. **Backbone H-bond proxy coordination:** ENS-only residues have higher backbone N–O proxy degree than matched/same-type controls. Raw pooled mean 1.994 vs other 1.729; unadjusted within-protein permutation p is not small (see table), but covariate-adjusted ENS-only coefficient is +0.428 [+0.025, +0.830] p=0.037, and same-protein exact-residue-type nearest controls (on RSA+Cα RMSF) differ by +0.877 [+0.327, +1.394] with 13/18 positive pairs and positive mean in all three proteins. This is the first raw-coordinate feature in our reanalyses that survives conventional controls for ENS-only; it is exploratory (one of many metrics; small n=18; raw permutation not significant; controls do not match secondary structure) and suggests ENS-only residues are unusually embedded in backbone N–O coordination for their residue type/exposure/backbone flexibility. It is not proof of mechanism or of a sequence-specific H-bond network.
2. **No evidence for enhanced side-chain H-bond/polar network in SLAE-only; direction is if anything lower.** Side-chain polar partner count is similar or lower: raw group means ENS-only 0.825, SLAE-only 0.648, both-high 1.030, other 0.838 (polar-capable residues only: n=9/15/14/174). Covariate-adjusted SLAE-only coefficient is ~-0.054 [-0.341, +0.232] p=0.711; matched SLAE-only difference -0.349 [-0.719, +0.042]. Both-high is numerically higher raw but adjusted CI spans zero. Because this proxy ignores direction/angles and includes all N/O proximity, it cannot establish absence of directional H-bond rewiring; it simply provides no positive support for the SLAE-only 'more H-bond network' idea.
3. **Packing contacts are largely explained by conventional structure/mobility.** Raw SLAE-only has fewer side-chain heavy-atom packing partners (mean 1.857 vs 2.784; unadjusted diff -0.926 [-1.480, -0.305], perm p=0.043) and fewer persistent (>=50% frames) packing partners (1.741 vs 2.870; diff -1.129 [-1.769, -0.399], perm p=0.026); both-high is lower raw too. But adjusted OLS coefficients collapse toward zero: SLAE-only partner count +0.010 [-0.302, +0.323], persistent -0.087 [-0.522, +0.347]; both-high partner count +0.078 [-0.276, +0.433], persistent +0.038 [-0.395, +0.471]. Packing count correlates strongly negatively with RSA (−0.877) and raw mobility, so the raw deficit reflects exposed/flexible selective residues rather than a group-specific contact phenotype. ENS-only matched packing difference is positive vs matched controls, not a deficit.
4. **Raw H-bond/contact proxies correlate only weakly with model residuals:** bb degree vs ENS residual ρ≈−0.03/SLAE −0.05; polar partner count +0.125/+0.039; packing count +0.002/−0.089. They do not confirm either representation residual ranking; they are independent raw descriptors. The ENS-only backbone coordination finding is a hypothesis for higher-order/structural follow-up and prospective validation, not a finished result.
5. Limitations: distance-only heavy-atom proxies with no H/angles/protonation; P100 1 ns frames; only three proteins; residue-type FE/matching controls do not capture secondary structure or tertiary packing environment fully; no multiplicity correction and multiple exploratory metrics. Tier 0 only; do not write mechanism/functional claim.

Outputs: `hbond_contact_group_profiles.csv` (per-residue raw metrics), `hbond_contact_group_profiles.provenance.json`, `hbond_contact_group_summary.json`, this Markdown summary, scripts `audit_hbond_contact_profiles.py`, `summarize_hbond_contact_profiles.py`.
