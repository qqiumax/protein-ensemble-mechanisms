# Continuous C=(E+A)/2 and D=E−A: what the old residuals actually separate

Date: 2027-01-01 (goal round 9, old-data nuance follow-up; no new experiments/external data). **Tier 0 exploratory descriptive, in-sample three discovery proteins.** Script `05-analysis/scripts/continuous_scores_nuance_audit.py`; JSON `continuous_scores_interpretation.json`. Inputs corrected canonical residuals, round4 DSSP, existing L0/L1/L2 token-stability tables. E=`resid_z` (ENS continuous-latent residual), A=`slae_angular_resid_z` (SLAE angular residual), C=(E+A)/2 shared/in-phase score, D=E−A signed discordance (positive ENS-dominant). D_calc matches canonical D to <1e-12. No superseded values.

## 1. Shared C and discordant D are orthogonal axes; most variance is discordant

| Score | overall mean | SD (ddof1) | per-protein SD DHFR / RNase / 2pu9 |
|---|---:|---:|---|
| resid_z | +0.0000 | 0.997 | 1.000 / 1.000 / 1.000 |
| slae_angular_resid_z | +0.0000 | 0.997 | 1.000 / 1.000 / 1.000 |
| C | +0.0000 | 0.824 | 0.797 / 0.838 / 0.853 |
| D | -0.0000 | 1.124 | 1.207 / 1.091 / 1.043 |

Pearson Corr(C,D)=+4.89e-17 (Spearman -0.0014). Because E and A have equal variance (both SD .997), Cov(C,D)=(Var(E)−Var(A))/4≈0 is algebraic, not a discovery. C=(E+A)/2 has SD only **0.824**, D=E−A has SD **1.124**: the shared in-phase component is compressed by positive E–A coupling, while the model-discordant contrast is larger. C and D are near-independent coordinates—Agreement and Disagreement are not two ends of one axis.

## 2. Continuous C and D are linearly neutral to secondary structure; helix/coil contrast is a tail phenomenon

| SS | n | ENS E mean (SD) | SLAE A mean (SD) | C mean (SD) | D mean (SD) |
|---|---:|---:|---:|---:|---:|
| helix | 116 | +0.007 (1.029) | +0.017 (0.880) | +0.012 (0.755) | -0.010 (1.177) |
| strand | 98 | -0.017 (0.943) | -0.028 (0.849) | -0.022 (0.740) | +0.011 (1.017) |
| coil | 179 | +0.005 (1.011) | +0.004 (1.139) | +0.004 (0.910) | +0.001 (1.150) |

| Score | Kruskal–Wallis p across SS classes | eta² (between-SS / total) | Spearman vs DSSP H_occ |
|---|---:|---:|---:|
| resid_z | 0.987 | 0.00009 | -0.005 |
| slae_angular_resid_z | 0.850 | 0.00029 | -0.012 |
| C | 0.971 | 0.00025 | -0.003 |
| D | 0.865 | 0.00005 | -0.033 |

Helix vs coil, ENS-only helix-rich (12/18=66.7% vs other 28.3%, Fisher OR5.07 p=.0012) and SLAE/both coil-rich are therefore **threshold-tail composition differences**, not a linear shift of continuous E, A, C or D with helix occupancy. This strongly supports reading the four ENS-only/SLAE-only/both/other groups as quadrants/tails of a continuous distribution whose structural correlates differ mainly in the tails; continuous C/D are structurally near-neutral in bulk.

## 3. Spearman correlations: C is more token-coupled; D is more mobility-contrast-like but weak

| Variable | E (ENS resid) | A (SLAE resid) | C shared | D discordant | n |
|---|---:|---:|---:|---:|---:|
| rsa_median | -0.010 | +0.110 | +0.054 | -0.078 | 393 |
| CA_RMSF_A | -0.016 | +0.054 | +0.015 | -0.056 | 393 |
| sidechain_heavy_RMSF_A | +0.017 | +0.172 | +0.101 | -0.121 | 377 |
| chi1_circvar | -0.000 | +0.090 | +0.039 | -0.054 | 341 |
| BW_z | +0.719 | +0.254 | +0.583 | +0.399 | 393 |
| dssp_H_occ | -0.005 | -0.012 | -0.003 | -0.033 | 393 |
| dssp_E_occ | -0.012 | +0.035 | +0.019 | -0.038 | 393 |
| L0_min_half_agreement | -0.104 | -0.180 | -0.167 | +0.057 | 393 |
| L0_full_divergent | +0.348 | +0.272 | +0.371 | +0.088 | 393 |
| L1_agree | -0.115 | -0.108 | -0.128 | +0.004 | 393 |
| L1_div | +0.283 | +0.120 | +0.233 | +0.132 | 393 |
| L2_agree | -0.115 | -0.123 | -0.133 | +0.032 | 393 |
| L2_div | +0.311 | +0.116 | +0.260 | +0.144 | 393 |

Key readings: C tracks discrete-token instability far more than D (L0 full-token divergence ρ +.371 vs +.088; L1 divergence +.233 vs +.132; L2 divergence +.260 vs +.144; half-set agreements negative for C −.167/−.128/−.133 vs D near zero). C also weakly positive with raw sidechain-heavy RMSF +.101, while D is weakly negative −.121. Raw BW_z correlates with both E (+.719) and to a lesser degree A (+.254), so C +.583 > D +.399. RSA/Cα RMSF/χ1 associations with both C,D are small (|ρ|≤.11).

### Per-protein Spearman with token divergence / sidechain mobility / helix occupancy

| Protein | Score | L0 divergence | L1 divergence | L2 divergence | L0 agreement | raw sidechain RMSF | DSSP H_occ |
|---|---|---:|---:|---:|---:|---:|---:|
| 3dau_A | C | +0.182 | +0.113 | +0.198 | -0.125 | +0.114 | -0.200 |
| 3dau_A | D | +0.034 | +0.102 | +0.194 | +0.029 | -0.101 | +0.011 |
| 7rsa_A | C | +0.548 | +0.325 | +0.350 | -0.261 | +0.165 | +0.085 |
| 7rsa_A | D | +0.230 | +0.238 | +0.064 | +0.105 | -0.161 | +0.030 |
| 2pu9_A | C | +0.481 | +0.351 | +0.316 | -0.147 | -0.004 | +0.182 |
| 2pu9_A | D | -0.003 | +0.097 | +0.133 | +0.062 | -0.147 | -0.122 |

C–token divergence coupling is protein-dependent and strong in RNase A (+.55 L0 divergence) and 2pu9 (+.48), weaker in DHFR (+.18). D–token coupling is consistently weak (+.23 RNase, +.03 DHFR, −.00 2pu9). Sidechain RMSF relation: C +.11/+.16/+.00 (DHFR/RNase/2pu9); D −.10/−.16/−.15 (negative direction in all three but small). C is not simply a physical mobility score; a substantial part of its covariance with token divergence is protein-specific.

## 4. How much of continuous C vs D is accounted for by conventional structure and token instability?

n=377 complete cases. Outcomes standardized (C_z,D_z). OLS in-sample R², adjusted R² and leave-one-protein-out (LOPO) cross-validated R²; protein fixed effects always included. Structure block: RSA, Cα RMSF, raw sidechain RMSF, DSSP helix occupancy, strand occupancy. Token block: L0/L1/L2 half-set agreement + L0/L1/L2 divergence indicators. No causal claim; blocks partly correlated.

| Outcome | Predictors | in-sample R² | adjusted R² | LOPO R² |
|---|---|---:|---:|---:|
| C_z | protein FE only | 0.000 | -0.005 | -0.000 |
| C_z | structure block | 0.024 | 0.005 | -0.010 |
| C_z | token block | 0.169 | 0.151 | +0.089 |
| C_z | structure + token | 0.195 | 0.166 | +0.078 |
| D_z | protein FE only | 0.000 | -0.005 | -0.000 |
| D_z | structure block | 0.030 | 0.011 | -0.011 |
| D_z | token block | 0.060 | 0.039 | +0.015 |
| D_z | structure + token | 0.081 | 0.048 | -0.006 |

C is moderately accounted for by ENSEMBITS discrete-token instability (token block in-sample R² 0.169, adjusted 0.151, LOPO +0.089); adding conventional structure raises in-sample to 0.195 but does not improve cross-protein prediction (LOPO +0.078). D is largely not accounted for by either block (structure R² 0.030, token R² 0.060, combined 0.081; LOPO ≤+0.015 and combined −0.006). Thus the shared C axis overlaps a generic same-encoder token/quantization component, whereas the discordant D axis is not primarily token-boundary-driven or conventional mobility/exposure-driven by these descriptors; it may carry complementary modality information or unexplained representation noise.

### Standardized full-model coefficients (descriptive; token metrics collinear, individual coefficients not causal effects)

| Predictor (per SD) | C_z beta [95% HC3 CI], p | D_z beta [95% HC3 CI], p |
|---|---:|---:|
| rsa_median | +0.032 [-0.119, +0.183], p=0.675 | +0.073 [-0.098, +0.244], p=0.4049 |
| CA_RMSF_A | -0.310 [-0.540, -0.081], p=0.008013 | +0.321 [+0.085, +0.557], p=0.00764 |
| sidechain_heavy_RMSF_A | +0.260 [+0.026, +0.494], p=0.02939 | -0.336 [-0.577, -0.094], p=0.0064 |
| dssp_H_occ | -0.089 [-0.204, +0.027], p=0.1318 | +0.026 [-0.100, +0.152], p=0.6831 |
| dssp_E_occ | -0.057 [-0.175, +0.062], p=0.3505 | +0.050 [-0.077, +0.178], p=0.4395 |
| L0_min_half_agreement | +0.138 [+0.003, +0.273], p=0.04506 | +0.135 [+0.014, +0.256], p=0.0291 |
| L1_agree | -0.007 [-0.137, +0.122], p=0.9097 | +0.017 [-0.127, +0.161], p=0.8188 |
| L2_agree | -0.015 [-0.142, +0.113], p=0.824 | +0.094 [-0.060, +0.248], p=0.2299 |
| L0divf | +0.412 [+0.279, +0.545], p=1.266e-09 | +0.109 [-0.022, +0.241], p=0.1039 |
| L1divf | +0.039 [-0.082, +0.161], p=0.5237 | +0.073 [-0.088, +0.235], p=0.3734 |
| L2divf | +0.127 [+0.022, +0.233], p=0.01739 | +0.181 [+0.028, +0.334], p=0.02023 |

In the full model, L0 full-token divergence is the dominant token correlate of C (+0.412 SD per SD, CI +.279,+.545) and smaller/non-significant for D (+.109, CI −.022,+.241). D's largest conditional coefficients are Cα RMSF +0.321 and raw sidechain RMSF −0.336 (opposite signs; these correlated mobility covariates should not be over-interpreted causally): discordance leans ENS-high/SLAE-low at relatively higher backbone mobility with lower sidechain mobility, and vice versa. The low R²/LOPO for D cautions that these are weak conditional associations, not a predictive model.

## 5. What this adds to the nuance map (Tier 0 exploratory)

1. **C and D are orthogonal coordinates.** Shared in-phase signal C has smaller variance (SD .824) than discordant contrast D (SD1.124). Agreement is not the opposite of disagreement; a residue can be high/low on either independently. Binary four-group labels are quadrants/tails of these continuous axes and should not be reified as biological classes.
2. **The helix-rich ENS-only/coil-rich SLAE-only pattern is a tail phenomenon.** Continuous C/D are linearly neutral to secondary structure (Kruskal p≥.865; eta²≤.0003; H_occ ρ≤.033). This reinforces that ENS-only/SLAE-only are threshold-tail selections driven by correlated structural composition, not evidence that helix occupancy continuously shifts the shared or discordant residual.
3. **C absorbs a generic token-boundary component; D is mostly token-independent.** Token instability predicts C moderately (token block R² .169, LOPO +.089; L0 divergence dominant) but D only weakly (R² .060, LOPO +.015; D–token correlations weak and not significant in full model). This qualifies the Tier 1 “shared” component: part of C’s variance is shared sensitivity of both residuals to ENSEMBITS discrete-token instability, especially RNase/2pu9; it is not purely physical convergence. The discordant D axis is the part less explained by token boundaries or conventional structure/mobility (combined R² .081, LOPO negative).
4. **D is weakly aligned with a backbone-vs-sidechain mobility contrast** (raw Spearman with sidechain RMSF −.121; conditional full-model CA RMSF positive/sidechain RMSF negative) and negatively/positively mirrored in C's weak sidechain mobility +.101. Effects small; do not call mechanism. Plausibly D captures complementary modality differences (ENS continuous latent may be more responsive to backbone/Cα geometry, SLAE to mobile sidechain environments), or representation-specific noise; old data cannot decide.
5. **Strategic reading:** the defensible shared signal C is moderate and partly token/quantization-coupled, not a pure physical phenotype; the most model-specific complementary information sits in D, which is orthogonal and not token-driven but also not strongly explained by old conventional observables. This is a more precise framing than “Agreement Tier1 + Disagreement mechanism”. Mechanism remains unproven; Tier 0 exploratory except the previously established Tier 1 measurement-level status of the underlying residual convergence, now qualified by its partial token overlap.

Outputs: `continuous_scores_interpretation.json`, this Markdown summary, script `05-analysis/scripts/continuous_scores_nuance_audit.py`.
