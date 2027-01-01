# Is C's token coupling an independent quantization-boundary effect, or mostly a shadow of raw continuous ENSEMBITS latent divergence?

Date: 2027-01-01 (goal round 10 old-data nuance follow-up; no new experiments/external data). **Tier 0 explanatory, in-sample three discovery proteins.** Script `05-analysis/scripts/token_continuous_mediation_audit.py`; JSON `token_continuous_mediation.json`. Corrected canonical residuals + raw continuous latent divergence `BW_z` + existing L0/L1/L2 token stability. E=`resid_z`, A=`slae_angular_resid_z`, C=(E+A)/2 standardized `Cstd_z`, D=E−A standardized `Dstd_z`. `BW_z` and discrete tokens derive from the same ENSEMBITS encoder; E was built from continuous `BW_z` residualized on conventional covariates. Tier 0; associations are not causal proof of direction.

## 1. Discrete-token instability tracks raw continuous latent divergence, especially in RNase A / 2pu9

| Variable | Spearman with L0 full-token divergence (all n=393) |
|---|---:|
| BW_z | +0.443 |
| resid_z | +0.348 |
| slae_angular_resid_z | +0.272 |
| Cstd | +0.371 |
| Dstd | +0.088 |
| L1divf | +0.491 |
| L2divf | +0.386 |
| L0_min_half_agreement | -0.621 |
| CA_RMSF_A | +0.101 |
| sidechain_heavy_RMSF_A | +0.053 |
| rsa_median | -0.095 |

L0 full-token divergence correlates with raw continuous ENSEMBITS divergence BW_z at ρ=+.443 overall; with ENS residual E +.348, SLAE residual A +.272, shared C +.371, discordant D +.088. Against raw local mobility/exposure, L0 divergence is nearly unrelated (CA RMSF +.101, raw sidechain RMSF +.053, RSA −.095). Token divergence is therefore not merely a proxy for conventional local flexibility; it behaves like a discrete readout/shadow of continuous latent dispersion from the same encoder.

| Protein | L0div vs BW_z | L0div vs E | L0div vs A | L0div vs C | L0div vs D |
|---|---:|---:|---:|---:|---:|
| 3dau_A | +0.137 | +0.156 | +0.136 | +0.182 | +0.034 |
| 7rsa_A | +0.609 | +0.586 | +0.323 | +0.548 | +0.230 |
| 2pu9_A | +0.429 | +0.387 | +0.430 | +0.481 | -0.003 |

The protein pattern of token coupling mirrors raw continuous latency: RNase A and 2pu9 show strong L0div–BW_z associations (+.609/+.429) and stronger C–token coupling; DHFR is weak on both (+.137 BW_z; C–L0div +.182). This suggests the apparent token coupling of shared C is largely the same continuous-dispersion variation expressed discretely, particularly in RNase/2pu9, rather than a separate quantization-only contamination unique to C.

## 2. Does the token block add explanatory variance beyond raw continuous BW_z?

OLS with protein fixed effects; outcomes E/A on original standardized-residual scale, C/D standardized. In-sample R²/adjusted R², LOPO = leave-one-protein-out CV R². Token block = L0/L1/L2 half-set agreement + L0/L1/L2 divergence indicators.

| Outcome | Predictors | in-sample R² | adjusted R² | LOPO R² |
|---|---|---:|---:|---:|
| resid_z | protein FE only | 0.000 | -0.005 | +0.000 |
| resid_z | raw continuous BW_z | 0.643 | 0.640 | +0.295 |
| resid_z | token block only | 0.187 | 0.170 | +0.117 |
| resid_z | BW_z + token block | 0.662 | 0.654 | +0.309 |
| slae_angular_resid_z | protein FE only | 0.000 | -0.005 | +0.000 |
| slae_angular_resid_z | raw continuous BW_z | 0.109 | 0.102 | +0.045 |
| slae_angular_resid_z | token block only | 0.089 | 0.070 | +0.033 |
| slae_angular_resid_z | BW_z + token block | 0.150 | 0.130 | +0.033 |
| Cstd_z | protein FE only | 0.000 | -0.005 | +0.000 |
| Cstd_z | raw continuous BW_z | 0.470 | 0.466 | +0.211 |
| Cstd_z | token block only | 0.178 | 0.161 | +0.108 |
| Cstd_z | BW_z + token block | 0.499 | 0.487 | +0.206 |
| Dstd_z | protein FE only | 0.000 | -0.005 | +0.000 |
| Dstd_z | raw continuous BW_z | 0.175 | 0.169 | +0.081 |
| Dstd_z | token block only | 0.053 | 0.033 | +0.005 |
| Dstd_z | BW_z + token block | 0.207 | 0.188 | +0.095 |

Raw continuous BW_z alone explains most residual variance it can see: E R² .643 (LOPO +.295), C .470 (LOPO +.211), D .175 (LOPO +.081), A .109 (LOPO +.045). Token block alone explains less (E .187, C .178, A .089, D .053; LOPO +.117/+.108/+.033/+.005). Adding tokens on top of BW_z raises in-sample R² only ~.02–.04 (E .643→.662; A .109→.150; C .470→.499; D .175→.207); LOPO changes are E +.295→+.309, A +.045→+.033 (worse), C +.211→+.206 (no gain), D +.081→+.095 (+.014). The token block thus provides small/no cross-protein generalization beyond continuous dispersion; most of what token metrics know about C is already in raw continuous ENSEMBITS latency.

### Standardized full-model coefficients (BW_z + token block, protein FE, n=393; descriptive, token metrics collinear)

| Predictor (per SD) | E (ENS resid) | A (SLAE resid) | C shared | D discordant |
|---|---:|---:|---:|---:|
| BW_z | +0.879 [+0.744,+1.015], p=3.56e-37 | +0.316 [+0.183,+0.449], p=3.27e-06 | +0.725 [+0.582,+0.868], p=2.3e-23 | +0.502 [+0.387,+0.616], p=1.11e-17 |
| L0_min_half_agreement | +0.007 [-0.072,+0.086], p=0.867 | -0.033 [-0.146,+0.081], p=0.574 | -0.016 [-0.106,+0.074], p=0.732 | +0.035 [-0.079,+0.149], p=0.546 |
| L1_agree | -0.004 [-0.097,+0.089], p=0.935 | -0.010 [-0.132,+0.112], p=0.873 | -0.008 [-0.104,+0.088], p=0.864 | +0.005 [-0.127,+0.138], p=0.936 |
| L2_agree | +0.038 [-0.045,+0.121], p=0.374 | -0.100 [-0.235,+0.035], p=0.147 | -0.038 [-0.140,+0.064], p=0.47 | +0.122 [-0.009,+0.254], p=0.0688 |
| L0divf | +0.042 [-0.040,+0.124], p=0.312 | +0.176 [+0.053,+0.299], p=0.00506 | +0.132 [+0.039,+0.226], p=0.00539 | -0.119 [-0.245,+0.007], p=0.0647 |
| L1divf | +0.004 [-0.094,+0.103], p=0.929 | -0.064 [-0.183,+0.056], p=0.297 | -0.036 [-0.128,+0.057], p=0.446 | +0.061 [-0.079,+0.200], p=0.394 |
| L2divf | +0.144 [+0.056,+0.232], p=0.00136 | -0.024 [-0.144,+0.096], p=0.693 | +0.073 [-0.018,+0.164], p=0.118 | +0.150 [+0.019,+0.281], p=0.0253 |

After controlling raw continuous BW_z: E's token coefficients largely vanish (L0 divergence +.042 p=.312; only L2 divergence +.144 p=.0014 remains small); A retains a residual L0-divergence coefficient +.176 p=.0051; C shared retains +.132 p=.0054; D token coefficients have inconsistent signs (L0div −.119 p=.065, L2div +.150 p=.025) and no coherent boundary direction. Raw BW_z is the dominant standardized predictor for E (+.879), C (+.725), D (+.502), and positive for A (+.316).

## 3. Within-protein: where does token information add beyond BW_z?

Adjusted R² difference (token block added to BW_z, same protein only). Positive = token metrics carry some extra in-protein variance beyond raw continuous BW_z.

| Protein | E ΔadjR² | A ΔadjR² | C ΔadjR² | D ΔadjR² |
|---|---:|---:|---:|---:|
| 3dau_A | -0.000 | -0.016 | -0.009 | -0.008 |
| 7rsa_A | +0.014 | +0.057 | +0.042 | +0.020 |
| 2pu9_A | +0.004 | +0.073 | +0.046 | +0.018 |

For E, token metrics add essentially nothing within any protein (DHFR −.000, RNase +.014, 2pu9 +.004). For A and C, small positive token increments occur only in RNase A (+.057 A / +.042 C) and 2pu9 (+.073 A / +.046 C); DHFR increments are zero/negative (A −.016/C −.009). This localizes the residual token-boundary component to RNase A/2pu9 SLAE/shared residual and explains why token adjustment attenuates their E–A convergence more than DHFR's. It is small relative to total variance and could reflect either genuine additional tokenization-sensitive signal or same-encoder noise; old data cannot decide causality.

## 4. Refined verdict / update to N8

1. **The earlier statement “shared C is partly generic same-encoder token/quantization-coupled” needs a mechanistic refinement:** token divergence is itself strongly tied to raw continuous ENSEMBITS latent dispersion (L0div–BW_z ρ+.443; RNase +.609,2pu9 +.429,DHFR +.137). Most of the token–C association is therefore **consistent with being a discrete shadow of the same continuous latent divergence** that already defines E, not clear evidence of an extra independent quantization artifact. On top of raw BW_z, the whole token block adds only ~2–4% in-sample R² and negligible/negative LOPO generalization for A and C; within protein, residual token increments are small and confined to RNase/2pu9.
2. **This does not make C a pure physical signal.** BW_z, E and discrete tokens all come from the same ENSEMBITS encoder; E is constructed from continuous BW_z. Their overlap cannot serve as independent physical validation. What it does meaningfully say: token instability is not an unrelated contaminant layer; it largely indexes continuous latent dispersion magnitude. The shared C–SLAE convergence likely reflects some ENS continuous latent heterogeneity that SLAE angular residual also partially tracks (A–BW_z ρ+.254), with token metrics being an imperfect discrete readout of that heterogeneity. True physical origin remains open.
3. **D remains the relatively token-independent model-discordance axis.** Raw token coupling with D is weak (L0div ρ+.088) and tokens add only ~.014 LOPO beyond BW_z; no coherent token direction in full coefficients. Its partial link to raw BW_z (R² .175; standardized +.502) is expected because D=E−A and E is driven by BW_z. D's remaining variance is not explained by tokens or conventional structure; physical modality vs representation noise unresolved.
4. **Protein-specific story strengthened:** RNase A and 2pu9 have strong L0div–BW_z coupling and small residual token/SLAE increments; DHFR token metrics add nothing beyond raw continuous latency. The three-protein “Agreement” should be interpreted as a moderate shared measurement-level signal with protein-specific mixture of continuous latent dispersion and a smaller residual tokenization-sensitive component in RNase/2pu9, not three identical mechanisms. Tier 0 explanatory; no new experiments/downloads; no mechanism upgrade.

Outputs: `token_continuous_mediation.json`, this Markdown summary, script `05-analysis/scripts/token_continuous_mediation_audit.py`.
