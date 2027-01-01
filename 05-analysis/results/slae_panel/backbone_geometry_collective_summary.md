# Higher-order backbone geometry audit: DSSP occupancy, collective Cα modes, and re-test of the ENS-only backbone H-bond lead

Date: 2027-01-01 (goal round 4). **Tier 0 exploratory, in-sample three discovery proteins; not confirmatory.** Raw geometry scripts `audit_backbone_geometry_collective.py` -> `backbone_geometry_collective_profiles.csv`/`.provenance.json`, `dssp_secondary_structure_occupancy.csv`; summary `summarize_backbone_geometry_collective.py` -> this file + `backbone_geometry_collective_summary.json`. All inputs corrected canonical; no superseded values.

Definitions: DSSP from mdtraj.compute_dssp(simplified=True) on each replica P100, class fractions averaged over R1–R3 (H helix, E strand, C coil/turn). Collective Cα modes: P100 R1–R3 pooled 300 frames per protein, Cα Cartesian coordinates (Å) globally mean-centred, SVD; top10 variance contribution per residue / total residue variance = `ca_pca_top10_var_fraction`; sqrt(top10 contribution)=`ca_pca_top10_rms_A`; top1 analogous. Global top10 share of total coordinate variance: DHFR 0.662, RNase 0.808, 2pu9 0.772.

## 1. Secondary-structure composition differs strongly by group

| DSSP occupancy | ENS-only mean (n=18) | SLAE-only mean (n=19) | both-high mean (n=20) | other mean (n=336) |
|---|---:|---:|---:|---:|
| dssp_H_occ | 0.652 | 0.213 | 0.225 | 0.283 |
| dssp_E_occ | 0.130 | 0.222 | 0.097 | 0.267 |
| dssp_C_occ | 0.218 | 0.565 | 0.677 | 0.450 |

ENS-only is alpha-helix-rich (65.2% helix frames vs 28.3% other; median occupancy 0.952), SLAE-only and both-high are coil-rich (56.5% and 67.7% coil vs 45.0% other). This is a raw structural-composition difference not captured by residue type/RSA/Cα RMSF/sidechain mobility.

## 2. Higher-order collective Cα metrics: no positive ENS-only or SLAE-only excess

| Metric | ENS-only mean | SLAE-only mean | both-high mean | other mean | Unadjusted ENS-only diff [CI], perm p | Unadjusted SLAE-only diff [CI], perm p |
|---|---:|---:|---:|---:|---|---|
| dssp_H_occ | 0.652 | 0.213 | 0.225 | 0.283 | +0.369 [+0.155, +0.574], p=0.000 | -0.070 [-0.234, +0.119], p=0.496 |
| dssp_E_occ | 0.130 | 0.222 | 0.097 | 0.267 | -0.137 [-0.270, +0.033], p=0.174 | -0.045 [-0.214, +0.151], p=0.688 |
| dssp_C_occ | 0.218 | 0.565 | 0.677 | 0.450 | -0.232 [-0.394, -0.050], p=0.039 | +0.115 [-0.101, +0.323], p=0.306 |
| ca_pca_top10_var_fraction | 0.586 | 0.546 | 0.628 | 0.590 | -0.005 [-0.080, +0.076], p=0.888 | -0.044 [-0.120, +0.031], p=0.179 |
| ca_pca_top10_rms_A | 0.780 | 0.754 | 0.958 | 0.866 | -0.087 [-0.293, +0.144], p=0.615 | -0.113 [-0.309, +0.107], p=0.501 |
| ca_pca_top1_var_fraction | 0.143 | 0.140 | 0.224 | 0.197 | -0.054 [-0.126, +0.030], p=0.092 | -0.057 [-0.110, +0.002], p=0.072 |

### Covariate-adjusted OLS (HC3)

Model: metric ~ group + protein FE + residue-type FE + RSA + Cα RMSF + raw sidechain-heavy RMSF (n=377 complete cases).

| Metric | n | R² | ENS-only beta [95% CI], p | SLAE-only beta [95% CI], p | both-high beta [95% CI], p |
|---|---:|---:|---|---|---|
| ca_pca_top10_var_fraction | 377 | 0.658 | +0.011 [-0.029, +0.050], p=0.597 | -0.031 [-0.083, +0.022], p=0.250 | +0.018 [-0.041, +0.078], p=0.541 |
| ca_pca_top10_rms_A | 377 | 0.948 | +0.048 [-0.006, +0.103], p=0.080 | -0.020 [-0.083, +0.043], p=0.530 | +0.069 [-0.031, +0.170], p=0.175 |
| ca_pca_top1_var_fraction | 377 | 0.486 | -0.037 [-0.097, +0.023], p=0.226 | -0.046 [-0.092, -0.001], p=0.047 | +0.020 [-0.049, +0.088], p=0.574 |
| ca_total_var_A2 | 377 | 0.836 | +0.075 [-0.284, +0.434], p=0.683 | +0.000 [-0.458, +0.458], p=1.000 | -0.038 [-0.501, +0.425], p=0.872 |

Top10 collective variance fraction is indistinguishable across groups (ENS-only ~0.586 vs other ~0.590; adjusted +0.011 [−0.029,+0.050] p=.597). Top10 collective RMS is numerically lower raw for ENS-only (−0.087 Å) and not higher after adjustment (+0.048 [−0.006,+0.103] p=.080). PC1-dominance fraction is slightly lower in SLAE-only adjusted (−0.046 [−0.092,−0.001] p=.047, one of many metrics, nominal/uncorrected; raw 0.140 vs 0.197) and not altered in ENS-only. Total Cα variance differences vanish after adjustment. Overall no higher-order collective mode excess for ENS-only or SLAE-only is established by these descriptors.

## 3. Re-test of round-3 ENS-only backbone H-bond lead: explained by secondary structure

Outcome `bb_degree_total_mean` (backbone N(non-PRO)–O proxy ≤3.5 Å |i−j|≥2, from round 3). OLS HC3.

| Model | n | R² | ENS-only beta [95% CI], p | SLAE-only beta [95% CI], p | both-high beta [95% CI], p |
|---|---:|---:|---|---|---|
| Base: protein+residue-type FE+RSA+Cα RMSF+sidechain RMSF (round3 model) | 377 | 0.341 | +0.429 [+0.024, +0.834], p=0.038 | -0.304 [-0.815, +0.208], p=0.245 | -0.434 [-0.917, +0.049], p=0.078 |
| + DSSP helix occupancy + strand occupancy | 377 | 0.681 | -0.269 [-0.679, +0.140], p=0.197 | -0.072 [-0.433, +0.288], p=0.695 | -0.258 [-0.643, +0.128], p=0.190 |
| DSSP H+E only with protein+residue-type FE (no RSA/mobility) | 377 | 0.637 | -0.341 [-0.781, +0.099], p=0.128 | -0.042 [-0.423, +0.340], p=0.831 | -0.217 [-0.637, +0.203], p=0.311 |

Helix occupancy coefficient on backbone proxy degree: +1.873 per unit occupancy [+1.642, +2.105], p=1.07e-56. ENS-only coefficient flips from +0.429 (p=.038) to −0.269 [−0.679,+0.140] p=.197 after adding helix+strand occupancy; R² rises 0.341→0.681. **The round-3 ENS-only backbone coordination lead is therefore downgraded: it is essentially alpha-helix secondary-structure enrichment, not an independent higher-order backbone-network signature beyond secondary structure.**

## 4. Spearman correlations

| Metric | RSA | Cα RMSF | raw sidechain RMSF | ENS resid_z | SLAE resid_z |
|---|---:|---:|---:|---:|---:|
| bb_degree_total_mean | -0.352 (n=393) | -0.436 (n=393) | -0.339 (n=377) | -0.029 (n=393) | -0.052 (n=393) |
| dssp_H_occ | -0.020 (n=393) | -0.116 (n=393) | -0.059 (n=377) | -0.005 (n=393) | -0.012 (n=393) |
| dssp_E_occ | -0.353 (n=393) | -0.374 (n=393) | -0.313 (n=377) | -0.012 (n=393) | +0.035 (n=393) |
| dssp_C_occ | +0.417 (n=393) | +0.584 (n=393) | +0.449 (n=377) | +0.006 (n=393) | +0.026 (n=393) |
| ca_pca_top10_var_fraction | +0.262 (n=393) | +0.690 (n=393) | +0.479 (n=377) | -0.024 (n=393) | -0.043 (n=393) |
| ca_pca_top10_rms_A | +0.529 (n=393) | +0.935 (n=393) | +0.728 (n=377) | +0.011 (n=393) | +0.037 (n=393) |
| ca_pca_top1_var_fraction | +0.064 (n=393) | +0.302 (n=393) | +0.186 (n=377) | -0.061 (n=393) | +0.011 (n=393) |

Backbone proxy degree tracks helix occupancy strongly (ρ=+0.666) and coil occupancy negatively (−0.595). DSSP occupancies are essentially uncorrelated with the model residuals (helix vs ENS/SLAE resid −0.005/−0.012; strand −0.012/+0.035; coil +0.006/+0.026); collective Cα metrics also weakly related (top10 fraction vs ENS/SLAE −0.024/−0.043; top10 RMS +0.011/+0.037). Thus helix enrichment characterizes ENS-only membership but does not globally rank either model residual.

## 5. Nearest-neighbour matched sensitivity for collective metrics

Same protein, exact residue type, nearest on RSA+Cα RMSF+raw sidechain RMSF from `other`; paired bootstrap CI.

| Metric | ENS-only diff [CI], positive pairs | SLAE-only diff [CI] | both-high diff [CI] |
|---|---|---|---|
| ca_pca_top10_var_fraction | +0.035 [-0.034, +0.108], 13/18 | -0.043 [-0.107, +0.023], 5/18 | -0.009 [-0.081, +0.062], 9/19 |
| ca_pca_top10_rms_A | +0.125 [-0.008, +0.281], 13/18 | +0.011 [-0.127, +0.180], 6/18 | +0.012 [-0.110, +0.143], 9/19 |
| ca_pca_top1_var_fraction | -0.009 [-0.081, +0.071], 7/18 | -0.038 [-0.112, +0.032], 6/18 | -0.013 [-0.083, +0.061], 8/19 |

## 6. Verdict and representation-sensitivity artefact check

1. **Round-3 'new ENS-only lead' is withdrawn as an independent signature.** ENS-only residues are strongly helix-enriched (mean helix occupancy 0.652 vs 0.283 other; median 0.952), helix occupancy is the main driver of backbone N–O proxy degree, and adding DSSP helix+strand occupancy removes the ENS-only adjusted coefficient (+0.429→−0.269, CI crosses zero; R² 0.341→0.681). The earlier positive adjusted/matched result is therefore explained by secondary-structure embedding; do not cite it as higher-order coordination beyond conventional structure. It remains a useful descriptive observation that ENS-only membership is helix-rich whereas SLAE-only/both-high are coil-rich.
2. **Higher-order collective Cα modes do not rescue an ENS-only or SLAE-only increment:** top10 collective variance fraction identical (adjusted ENS +0.011 p=.60; SLAE −0.031 p=.25), top10 collective RMS not positively elevated, total variance differences vanish after adjustment; matched collective differences all exploratory and CIs in table. Isolated nominal lower PC1-dominance in SLAE-only (−0.046 p=.047 uncorrected) has unclear meaning and is not interpreted as mechanism/confirmed.
3. **Representation-sensitivity/artefact check limited:** workspace contains only the single reported ENSEMBITS checkpoint `bioemu_cath_misato_lam10/best.pt` (plus SLAE checkpoints); no alternative/shuffled/undertrained ENSEMBITS checkpoint is available without retraining. We did not retrain or fabricate an ablation. Therefore an encoder-specific sensitivity to alpha-helical backbone geometry remains an untested alternative explanation for the helix-rich ENS-only membership; DSSP occupancy is not correlated with residual rank globally, which argues against a simple global helix bias of the residual but does not rule out threshold/selection effects.
4. **Next:** the hypothesis that ENS-only membership partly reflects helix-specific ENSEMBITS latent sensitivity vs SLAE should be tested by within-helix stratification / token-level analysis and, if possible, alternative checkpoint or perturbation ablations. No mechanism/functional claim. All Tier 0 exploratory, many metrics, small n=18/19/20, no multiplicity correction.

Outputs: `dssp_secondary_structure_occupancy.csv`, `backbone_geometry_collective_profiles.csv`/`.provenance.json`/`.audit.log`, `backbone_geometry_collective_summary.json`, this Markdown summary, scripts `audit_backbone_geometry_collective.py`, `summarize_backbone_geometry_collective.py`.
