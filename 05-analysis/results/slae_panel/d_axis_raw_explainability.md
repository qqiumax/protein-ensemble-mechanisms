# How much of the discordant D=E−A axis can existing raw descriptors explain?

Date: 2027-01-02 (goal round 11 old-data nuance follow-up; no new experiments/external data). **Tier 0 explanatory bounding/negative analysis, in-sample three discovery proteins.** Script `05-analysis/scripts/d_axis_raw_explainability_audit.py`; JSON `d_axis_raw_explainability.json`. Corrected canonical residuals + already-computed raw descriptor tables (round1/3/4): DSSP occupancy, Cα collective PCA, backbone H-bond proxy degree, side-chain polar/packing contacts, corrected χ1–χ3 torsion amplitude, raw mobility/exposure. E=`resid_z`, A=`slae_angular_resid_z`, C=(E+A)/2, D=E−A; C/D standardized for block models. No new measurements.

## 1. Univariate Spearman with raw descriptors: D associations are all weak

| Raw descriptor | n | Spearman with D | Spearman with C |
|---|---:|---:|---:|
| rsa_median | 393 | -0.078 | +0.054 |
| CA_RMSF_A | 393 | -0.056 | +0.015 |
| sidechain_heavy_RMSF_A | 377 | -0.121 | +0.101 |
| side_over_ca | 377 | -0.121 | +0.148 |
| side_minus_ca | 377 | -0.127 | +0.141 |
| chi1_circvar_mean | 341 | -0.054 | +0.039 |
| chi2_circvar_mean | 247 | -0.118 | +0.061 |
| chi3_circvar_mean | 98 | -0.170 | -0.068 |
| dssp_H_occ | 393 | -0.033 | -0.003 |
| dssp_E_occ | 393 | -0.038 | +0.019 |
| ca_pca_top10_var_fraction | 393 | +0.012 | -0.050 |
| ca_pca_top10_rms_A | 393 | -0.018 | +0.020 |
| ca_pca_top1_var_fraction | 393 | -0.065 | -0.045 |
| bb_degree_total_mean | 393 | -0.002 | -0.041 |
| bb_acceptor_degree_mean | 393 | -0.001 | +0.010 |
| sc_pack_partner_count_mean | 377 | +0.067 | -0.045 |
| sc_pack_persistent_partners_ge50 | 377 | +0.076 | -0.070 |
| sc_polar_partner_count_mean | 212 | +0.067 | +0.104 |
| sc_polar_persistent_partners_ge50 | 212 | +0.068 | +0.051 |
| chi1_circvar | 341 | -0.054 | +0.039 |

Largest raw univariate associations with D: χ3 circular variance −0.170 (n=98 only), sidechain-minus-Cα RMSF −0.127, raw sidechain RMSF −0.121, χ2 circular variance −0.118 (n=247), side_minus_ca/side_over_ca ~−.12; all |ρ|≤.17 and small. C raw associations are also weak (max sidechain-minus-Cα RMSF +.141, sidechain RMSF +.101, polar partner count +.104). Raw backbone H-bond degree, polar/packing contacts, DSSP helix/strand occupancy and collective Cα PCA are essentially uncorrelated with D (|ρ|≤.07). For comparison, D vs raw continuous ENSEMBITS divergence BW_z is +.399 and C vs BW_z +.583 (round10); the model-specific ENS continuous divergence variable is the only moderately related quantity among everything examined, and it is same-encoder, not an external raw physical descriptor.

## 2. OLS variance explained by raw descriptor blocks (protein FE; HC3 inference descriptive)

Outcome standardized C_z or D_z. LOPO = leave-one-protein-out cross-validated R²; negative means worse than predicting the left-out protein mean.

| Outcome | Raw block | n | in-sample R² | adjusted R² | LOPO R² |
|---|---|---:|---:|---:|---:|
| Cstd_z | mobility/exposure | 377 | 0.029 | 0.013 | +0.025 |
| Cstd_z | secondary/collective | 393 | 0.014 | -0.001 | -0.019 |
| Cstd_z | contact/H-bond | 377 | 0.005 | -0.005 | -0.010 |
| Cstd_z | core raw all | 377 | 0.114 | 0.085 | +0.042 |
| Dstd_z | mobility/exposure | 377 | 0.027 | 0.011 | +0.012 |
| Dstd_z | secondary/collective | 393 | 0.006 | -0.009 | -0.043 |
| Dstd_z | contact/H-bond | 377 | 0.010 | -0.001 | -0.009 |
| Dstd_z | core raw all | 377 | 0.054 | 0.023 | -0.082 |

For D_z, mobility/exposure explains only R² .027 (LOPO +.012); secondary/collective R² .006 (LOPO −.043); contact/H-bond R² .010 (LOPO −.009); the combined core raw block R² .054, adjusted .023, LOPO **−.082** (overfits and does not generalize across proteins). For C_z, core raw block R² .114, adjusted .085, LOPO +.042 (small but positive out-of-sample signal) — consistent with N9 that C has a weak raw mobility/exposure component beyond ENS continuous/token variance, but still far below BW_z/token explanatory levels. Individual core coefficients (e.g. CA RMSF/PCA RMS for C; RSA/packing for D) are conditional among correlated descriptors and small overall; they are not interpreted as mechanism.

## 3. Extended set including χ1/χ2/χ3 torsional amplitude (availability-limited subset)

Only residues carrying all three side-chain torsions have complete χ1–χ3 values: n=98 (DHFR36/RNase30/2pu9 32), strongly selected toward long polar/charged side chains. In-sample fit and LOPO:

| Outcome | n | in-sample R² | adjusted R² | LOPO R² |
|---|---:|---:|---:|---:|
| Cstd_z | 98 | 0.354 | 0.245 | -0.237 |
| Dstd_z | 98 | 0.184 | 0.047 | -0.374 |

The extended torsion set raises in-sample fit (C R² .354, D .184) but LOPO is severely negative (C −.237, D −.374): with only 98 selected residues and 12 correlated descriptors this is overfitting, not evidence that torsions explain D. No credible out-of-sample raw-descriptor model for D emerges.

## 4. What this bounds / means (Tier 0 explanatory)

1. **D is not strongly aligned with any raw structural/chemical descriptor already measured.** Across exposure, backbone/sidechain mobility, DSSP secondary structure, collective Cα modes, backbone H-bond proxy, side-chain polar contacts, packing contacts and χ1–χ3 amplitude, the largest univariate |Spearman| with D is ~.17 (χ3 only n98), and a combined core raw block explains only ~5% in-sample with negative cross-protein LOPO. Thus the relatively token-independent discordant axis D is also not simply a known conventional flexibility/exposure/structure axis.
2. **Possible meanings of D:** (a) representation-specific sensitivity/noise of ENSEMBITS vs SLAE that has no counterpart in our raw descriptors (maybe latent geometric differences not captured by scalar RMSF/DSSP/contact proxies); (b) a real physical modality contrast (e.g. backbone-collective vs side-chain-chemical environments) whose informative signal is not captured by the specific one-dimensional raw proxies we have; (c) residualization artifacts from separate log-BW residual models for ENS and SLAE. Old data cannot choose among these.
3. **What would be needed to decide:** independent trajectories/held-out proteins for out-of-sample replication of D’s structure; alternative checkpoints or representation ablations to test encoder-specific sensitivity; richer raw backbone/collective geometry or experimental dynamics order parameters to see if D tracks a real physical mode. Not more in-sample feature combinations on these 393 residues—the LOPO already shows that path overfits.
4. **Qualifies the project narrative:** shared C is the defensible moderate measurement-level signal, with dominant relation to ENS continuous latent dispersion BW_z (N9) and small token-shadow/raw mobility components. D is an orthogonal, largely token-independent but currently physically unexplained model-discordance axis; it should be presented as an open question/possible representation-specific sensitivity, not as evidence for a hidden mechanism. Tier 0 only; no new experiments/external data; no mechanism upgrade.

Outputs: `d_axis_raw_explainability.json`, this Markdown summary, script `05-analysis/scripts/d_axis_raw_explainability_audit.py`.
