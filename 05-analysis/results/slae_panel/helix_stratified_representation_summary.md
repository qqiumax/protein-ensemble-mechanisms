# Helix-stratified representation-sensitivity follow-up

Date: 2027-01-01 (goal round 5). **Tier 0 exploratory, in-sample three discovery proteins only; not confirmatory.** Script `05-analysis/scripts/helix_stratified_representation_audit.py`; JSON `helix_stratified_representation_summary.json`. Inputs corrected canonical per-residue residuals, round-4 DSSP occupancy, and existing ENSEMBITS token-stability tables L0/L1/L2. No superseded values.

Strata prespecified: helix-dominant `dssp_H_occ>=0.5` (n=116), else strand-dominant `dssp_E_occ>=0.5` (n=98), else coil (n=179). Token metrics: `L0_min_half_agreement` (higher=more stable half-set token), `L0_full_divergent` (binary full-token divergence), plus L1/L2 agreement and divergence. `D=ENS resid_z − SLAE resid_z`. Percentile bootstrap CIs (B=20,000, seed 20271101); HC3 OLS; Fisher z compares Spearman correlations; no multiplicity correction.

## 1. Group membership by secondary-structure stratum

| Group | helix | strand | coil | Total |
|---|---:|---:|---:|---:|
| ENS_only | 12 | 2 | 4 | 18 |
| SLAE_only | 4 | 4 | 11 | 19 |
| both_high | 5 | 2 | 13 | 20 |
| other | 95 | 90 | 151 | 336 |

- **ENS_only vs other helix-dominant enrichment:** 12/18 = 66.7% vs 95/336 = 28.3%; Fisher OR 5.07, two-sided p=0.001159 (uncorrected).
- **SLAE_only vs other helix-dominant enrichment:** 4/19 = 21.1% vs 95/336 = 28.3%; Fisher OR 0.68, two-sided p=0.6062 (uncorrected).
- **both_high vs other helix-dominant enrichment:** 5/20 = 25.0% vs 95/336 = 28.3%; Fisher OR 0.85, two-sided p=1 (uncorrected).

## 2. Continuous residuals and token metrics by secondary-structure class

| SS | n | ENS resid mean (SD) | SLAE resid mean (SD) | D mean (SD) | absD mean | L0 half agreement | L0 full divergent | L1 half agree | L2 half agree | BW_z mean |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| helix | 116 | +0.007 (1.029) | +0.017 (0.880) | -0.010 (1.177) | 0.927 | 0.685 | 0.491 | 0.356 | 0.152 | 2.379 |
| strand | 98 | -0.017 (0.943) | -0.028 (0.849) | +0.011 (1.017) | 0.842 | 0.738 | 0.429 | 0.423 | 0.238 | 2.304 |
| coil | 179 | +0.005 (1.011) | +0.004 (1.139) | +0.001 (1.150) | 0.912 | 0.707 | 0.380 | 0.411 | 0.260 | 2.620 |

Overall continuous residuals show essentially no helix shift: mean ENS resid_z +0.007 helix vs +0.005 coil / −0.017 strand; SLAE +0.017/+0.004/−0.028; D −0.010/+0.001/+0.011. Token instability is modestly higher in helices overall (L0 full-token divergence 0.491 helix vs 0.380 coil/0.429 strand; L1 half agreement 0.356 vs0.411/0.423; L2 0.152 vs0.260/0.238). Spearman H_occ correlations: ENS resid −0.005, SLAE −0.012, D −0.033, BW_z −0.032; L0 half agreement −0.114, L0 divergent +0.110, L2 half agreement −0.158.

### Tail fractions by SS

| SS | ENS resid>1 | SLAE resid>1 | D>1 | D<−1 | absD>1 |
|---|---:|---:|---:|---:|---:|
| helix | 0.190 | 0.121 | 0.198 | 0.198 | 0.397 |
| strand | 0.163 | 0.102 | 0.153 | 0.194 | 0.347 |
| coil | 0.162 | 0.207 | 0.223 | 0.218 | 0.441 |

ENS-high (>1) is slightly more frequent in helices (19.0%) than coil/strand (16.2%/16.3%), whereas SLAE-high (>1) is less frequent in helices (12.1%) than coil (20.7%). The ENS-only membership rule (>1 ENS and <0 SLAE) therefore has more opportunity in helices, but these marginal shifts are small and not a global residual-rank helix bias.

## 3. Continuous helix occupancy: adjusted OLS on residuals (n=377 complete cases, HC3)

Model: outcome ~ dssp_H_occ + protein FE + RSA + Cα RMSF + raw sidechain RMSF.

| Outcome | helix occupancy beta [95% CI], p | R² |
|---|---:|---:|
| resid_z | +0.014 [-0.240, +0.268], p=0.914 | 0.002 |
| slae_angular_resid_z | -0.049 [-0.263, +0.166], p=0.657 | 0.046 |
| D | +0.063 [-0.214, +0.339], p=0.658 | 0.027 |

No adjusted continuous helix-occupancy association with ENS residual, SLAE residual or discordance D. A global linear helix bias of either continuous residual is not supported.

## 4. Does token divergence couple to residuals differently in helices? OLS with interaction (protein FE, HC3, n=377)

Model: outcome ~ L0_full_divergent * dssp_H_occ + protein FE.

| Outcome | L0 divergence main effect [CI], p | helix occupancy main [CI], p | interaction divergence×helix [CI], p |
|---|---:|---:|---:|
| resid_z | +0.740 [+0.500, +0.980], p=1.406e-09 | -0.096 [-0.392, +0.200], p=0.5256 | +0.063 [-0.374, +0.500], p=0.7779 |
| slae_angular_resid_z | +0.601 [+0.339, +0.863], p=6.877e-06 | -0.083 [-0.347, +0.180], p=0.535 | +0.006 [-0.395, +0.406], p=0.9781 |
| D | +0.139 [-0.136, +0.414], p=0.3232 | -0.012 [-0.404, +0.379], p=0.9503 | +0.057 [-0.468, +0.582], p=0.8308 |

L0 full-token divergence is associated with higher continuous residual in both models generically (main effect ENS +0.740 [+0.500,+0.980] p<.0001; SLAE +0.601 [+0.339,+0.863] p<.0001) but the interaction with helix occupancy is null for ENS (+0.063 p=.778), SLAE (+0.006 p=.978) and D (+0.057 p=.831). Token-residual coupling does not appear helix-specific by this test.

## 5. Within helix-dominant residues (n=116): group profiles

| Group | n | ENS resid mean | SLAE resid mean | D mean | L0 half agree | L0 divergent frac | L1 half agree | L2 half agree | BW_z | CA RMSF Å | sidechain RMSF Å |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ENS_only | 12 | +1.479 | -0.757 | +2.236 | 0.833 | 0.333 | 0.525 | 0.267 | 4.746 | 0.882 | 1.394 |
| SLAE_only | 4 | -0.447 | +1.403 | -1.850 | 0.150 | 1.000 | 0.125 | 0.050 | 1.547 | 0.670 | 1.516 |
| both_high | 5 | +1.918 | +2.070 | -0.152 | 0.840 | 1.000 | 0.220 | 0.100 | 5.174 | 0.708 | 1.344 |
| other | 95 | -0.261 | -0.052 | -0.209 | 0.681 | 0.463 | 0.352 | 0.144 | 1.968 | 0.736 | 1.188 |

SLAE-only helix n=4 is very small; its token values (.150 agreement, divergence1.0) are descriptive only and unstable. ENS-only helix n=12 and both-high helix n=5 show high L0 token agreement (.833/.840) but still high ENS latent residual (1.479/1.918).

### ENS-only helix (n=12) minus other-group helix (n=95): bootstrap mean differences

| Metric | ENS-only helix mean | other-group helix mean | Difference [95% bootstrap CI] |
|---|---:|---:|---:|
| L0_min_half_agreement | 0.833 | 0.681 | +0.152 [-0.030, +0.309] |
| L0_full_divergent | 0.333 | 0.463 | -0.130 [-0.401, +0.163] |
| L1_half_agree | 0.525 | 0.352 | +0.173 [-0.044, +0.397] |
| L2_half_agree | 0.267 | 0.144 | +0.122 [-0.014, +0.282] |
| resid_z | 1.479 | -0.261 | +1.740 [+1.425, +2.113] |
| slae_angular_resid_z | -0.757 | -0.052 | -0.705 [-1.065, -0.345] |
| D | 2.236 | -0.209 | +2.445 [+2.025, +2.844] |

ENS-only vs other-group helices: token-agreement differences all have CIs including zero (L0 agreement +0.152 [−0.030,+0.309]; L1 +0.173 [−0.044,+0.397]; L2 +0.122 [−0.014,+0.282]). By construction ENS-only helices have much higher ENS residual (+1.740 [+1.425,+2.113]), lower SLAE residual (−0.705 [−1.065,−0.345]) and larger D (+2.445 [+2.025,+2.844]) than other-group helices. So the helical ENS-only residues are not distinguished by greater token instability; their L0 agreement point estimate is numerically higher (more stable) than other helices, though imprecise.

### Within helix-dominant residues: Spearman with continuous helix occupancy

| Outcome | rho | n |
|---|---:|---:|
| resid_z | +0.066 | 116 |
| slae_angular_resid_z | -0.071 | 116 |
| D | +0.105 | 116 |
| L0_min_half_agreement | -0.218 | 116 |
| L0_full_divergent | +0.116 | 116 |
| L1_half_agree | -0.229 | 116 |
| L2_half_agree | -0.152 | 116 |
| BW_z | -0.051 | 116 |

Within helices, how helical a residue is does not materially predict ENS residual (ρ +0.066), SLAE residual (−0.071) or D (+0.105); token agreement tends slightly lower with more helix occupancy (L0 −0.218), but this is not coupled to differential residual elevation.

## 6. Token–residual correlations: helix vs nonhelix (Fisher z)

| Residual | Token metric | helix rho (n=116) | nonhelix rho (n=277) | z | p |
|---|---|---:|---:|---:|---:|
| resid_z | L0_full_divergent | +0.383 | +0.335 | +0.49 | 0.621 |
| resid_z | L0_min_half_agreement | -0.042 | -0.136 | +0.85 | 0.395 |
| resid_z | L1_half_agree | -0.160 | -0.099 | -0.56 | 0.578 |
| resid_z | L2_half_agree | -0.031 | -0.156 | +1.13 | 0.260 |
| slae_angular_resid_z | L0_full_divergent | +0.314 | +0.261 | +0.52 | 0.604 |
| slae_angular_resid_z | L0_min_half_agreement | -0.183 | -0.185 | +0.02 | 0.983 |
| slae_angular_resid_z | L1_half_agree | -0.182 | -0.087 | -0.86 | 0.390 |
| slae_angular_resid_z | L2_half_agree | -0.021 | -0.165 | +1.30 | 0.194 |
| D | L0_full_divergent | +0.135 | +0.071 | +0.58 | 0.562 |
| D | L0_min_half_agreement | +0.046 | +0.054 | -0.07 | 0.941 |
| D | L1_half_agree | -0.045 | +0.017 | -0.55 | 0.579 |
| D | L2_half_agree | -0.028 | +0.045 | -0.66 | 0.512 |

All Fisher-z differences between helix and nonhelix token–residual correlations are small and non-significant (p≥.19). The generic positive coupling of L0 full-token divergence to both ENS and SLAE continuous residuals (higher residual at token-divergent sites) is present similarly in both strata and is not a helix-specific artefact.

## 7. Verdict (Tier 0 exploratory)

1. **ENS-only helix enrichment is real descriptive membership structure but not explained by a global continuous-residual helix bias.** Helix-dominant frequency ENS-only 12/18=66.7% vs other 95/336=28.3%, Fisher OR 5.07 p=.0012; SLAE-only 4/19=21.1% (OR .68 p=.61) and both-high 5/20=25% not enriched. Yet adjusted continuous helix occupancy coefficients on ENS residual +0.014 [−0.240,+0.268] p=.914, SLAE residual −0.049 [−0.263,+0.166] p=.657, D +0.063 [−0.214,+0.339] p=.658; SS-class residual means near zero. Marginal tails only slightly shifted (helices ENS>1 19.0% vs coil16.2%/strand16.3%; SLAE>1 lower12.1% vs coil20.7%). So helix enrichment is a joint-tail selection pattern, not a uniform upward shift of ENS residual in helices or downward SLAE globally.
2. **Discrete-token instability is mildly higher in helices overall, but it does not explain the helical ENS-only pattern.** Helix L0 full-token divergence .491 vs coil.380/strand.429 and lower L1/L2 agreement; yet ENS-only helical residues have high L0 agreement .833 (other helices .681; difference +.152 CI[−.030,+.309]) and divergence .333 (< other helices .463; diff −.130 CI[−.401,+.163]), with all token-metric differences imprecise. Both-high helix also has high L0 half-set agreement .840 (though full-token divergence is 1.0, so the two token metrics diverge for this n=5 group). The helical ENS-only residues carry high continuous ENS latent residual despite relatively stable discrete tokens (point direction), not because of token flipping. SLAE-only helix n=4 is too small to interpret.
3. **Token–residual coupling is generic, not helix-specific.** In helices and nonhelices alike, L0 full-token divergence associates positively with ENS residual (+.383/+.335) and SLAE residual (+.314/+.261); differences non-significant (p≥.62). Interaction models with continuous helix occupancy are null for ENS (+.063 p=.778), SLAE (+.006 p=.978), D (+.057 p=.831). The main token-divergence effect is positive for both models (ENS +0.740 [+0.500,+0.980] p<.0001; SLAE +0.601 [+0.339,+0.863] p<.0001), consistent with same-encoder quantization coupling affecting both residuals similarly, not specifically ENS in helices.
4. **Interpretation boundary:** evidence does not support a global helix bias or helix-specific token-instability artefact as the cause of ENS-only helix enrichment. It also cannot confirm encoder-specific sensitivity to alpha-helical backbone geometry because only a single ENSEMBITS checkpoint exists; no alternative/shuffled/undertrained encoder ablation was possible or fabricated. The residual-vs-token pattern for helical ENS-only residues (high continuous ENS residual, relatively stable tokens) is compatible with, but does not establish, a representation-specific continuous latent sensitivity rather than token quantization; it remains an untested hypothesis, not mechanism. Tier0 exploratory; small n, many comparisons, no multiplicity correction.

Outputs: `helix_stratified_representation_summary.json`, this Markdown summary, script `05-analysis/scripts/helix_stratified_representation_audit.py`.
