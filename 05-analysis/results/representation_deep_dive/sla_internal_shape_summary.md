# Internal/directional side-chain shape dispersion: does SLAE A track own-side-chain geometry? (goal round 18, Tier 0 explanatory)

Date: 2027-01-02. Existing ATLAS P100 frames R1–R3 only; no new MD/training/external data. For every residue/frame, protein heavy side-chain atoms (excluding backbone N/CA/C/O/OXT/H) were expressed in that residue's orthonormal N/CA/C backbone frame (origin Cα; Gram–Schmidt axes identical to ENSEMBITS frames). We measured RMS local-coordinate displacement from the residue mean across300 frames (orientation+internal conformation relative to backbone), normalized relative RMS, replica within/between RMS and ratio, and RMS dispersion of intra-residue side-chain heavy-atom pair distances for residues with≥2 side-chain heavy atoms. Linked to corrected canonical A/E/C/D and raw covariates, extending the round-17 radial external-environment audit. Tier0 explanatory only.

## 1. Correlations of internal side-chain shape dispersion

| Metric | n | SLAE A | ENS E | shared C | discordant D | raw sidechain RMSF | raw CA RMSF | RSA | χ1 circvar |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| sc_local_rms_A | 393 | +0.175 | +0.058 | +0.125 | -0.079 | +0.840 | +0.454 | +0.512 | +0.625 |
| sc_local_rel_rms | 393 | +0.196 | +0.096 | +0.163 | -0.074 | +0.886 | +0.612 | +0.559 | +0.757 |
| sc_pairdist_rms_A | 341 | +0.009 | -0.035 | -0.017 | -0.034 | +0.099 | -0.138 | +0.007 | +0.043 |
| sc_local_within_rms_A | 393 | +0.158 | +0.014 | +0.088 | -0.103 | +0.850 | +0.453 | +0.535 | +0.634 |
| sc_local_between_rms_A | 393 | +0.165 | +0.218 | +0.224 | +0.050 | +0.600 | +0.374 | +0.254 | +0.436 |
| sc_local_bw_ratio | 377 | +0.090 | +0.298 | +0.240 | +0.173 | +0.148 | +0.188 | -0.072 | +0.113 |

## 2. Internal shape dispersion by DSSP class and descriptive group

| Metric | helix mean | strand mean | coil mean | Kruskal p | eta² |
|---|---:|---:|---:|---:|---:|
| slae_angular_resid_z | 0.01706 | -0.0276 | 0.004051 | 0.8502 | 0.0003 |
| sc_local_rms_A | 0.6124 | 0.555 | 0.7426 | 0.0001589 | 0.0413 |
| sc_local_rel_rms | 0.3407 | 0.3271 | 0.4538 | 1.774e-08 | 0.0918 |
| sc_pairdist_rms_A | 0.09835 | 0.07363 | 0.06742 | 2.091e-06 | 0.0467 |
| sc_local_bw_ratio | 0.2815 | 0.3248 | 0.3157 | 0.8137 | 0.0067 |

| Group | n | SLAE A mean | local RMS (Å) | relative RMS | pairdist RMS (Å) | local between/within ratio |
|---|---:|---:|---:|---:|---:|---:|
| ENS_only | 18 | -0.659 | 0.6406 | 0.3795 | 0.0879 | 0.4368 |
| SLAE_only | 19 | +1.328 | 0.8340 | 0.4472 | 0.1033 | 0.2520 |
| both_high | 20 | +1.763 | 0.8622 | 0.5284 | 0.0741 | 0.5195 |
| other | 336 | -0.145 | 0.6361 | 0.3777 | 0.0759 | 0.2911 |

### Within contexts: Spearman with SLAE A

| Context | n | local RMS | relative RMS | pairdist RMS | local B/W ratio |
|---|---:|---:|---:|---:|---:|
| coil | 179 | +0.155 | +0.194 | +0.018 | +0.168 |
| coil_exposed_polar | 81 | +0.123 | +0.147 | -0.012 | +0.275 |
| SLAE_only | 19 | +0.175 | +0.100 | -0.056 | +0.591 |
| SLAE_only_coil | 11 | +0.100 | -0.009 | +0.067 | +0.503 |
| charged_coil | 47 | +0.082 | +0.085 | -0.031 | +0.110 |
| all | 393 | +0.175 | +0.196 | +0.009 | +0.090 |

Per-protein Spearman of SLAE A with local RMS / pair-distance RMS / local B/W ratio:

| Protein | local RMS | pairdist RMS | local B/W ratio |
|---|---:|---:|---:|
| 3dau_A | +0.191 | +0.039 | +0.008 |
| 7rsa_A | +0.278 | -0.140 | +0.193 |
| 2pu9_A | +0.037 | +0.159 | +0.146 |

## 3. Incremental models beyond conventional raw covariates, external radial env and explicit ENS geometry

Protein FE, complete cases n=377, standardized OLS HC3 descriptive, LOPO leave-one-protein-out R². Baseline B=CA RMSF+raw sidechain RMSF+RSA+DSSP H/E. Blocks: S internal side-chain shape (local RMS, relative RMS, between RMS, B/W ratio); E external radial env block (round17); G explicit ENS input geometry block (round16).

| Outcome | B R²/LOPO | B+S R²/LOPO | B+G R²/LOPO | B+G+S R²/LOPO | B+G+E+S R²/LOPO |
|---|---:|---:|---:|---:|---:|
| slae_angular_resid_z | 0.050/-0.004 | 0.139/+0.047 | 0.325/+0.249 | 0.339/+0.239 | 0.359/+0.206 |

### Standardized coefficients for SLAE A in B+G+S model (per SD; HC3 CI)

| Predictor | beta [95% CI] | p |
|---|---:|---:|
| CA_RMSF_A | -0.916 [-1.243,-0.589] | 3.992e-08 |
| sidechain_heavy_RMSF_A | +0.623 [+0.109,+1.137] | 0.01744 |
| rsa_median | -0.006 [-0.164,+0.153] | 0.9444 |
| dssp_H_occ | +0.139 [+0.020,+0.259] | 0.02245 |
| dssp_E_occ | +0.005 [-0.117,+0.128] | 0.9302 |
| ens_rot_rms | -0.008 [-0.146,+0.129] | 0.9046 |
| ens_trans_rms_A | +0.290 [+0.141,+0.438] | 0.000136 |
| ens_own_dih_rms | +0.557 [+0.428,+0.687] | 2.746e-17 |
| ens_nb_dih_rms | -0.120 [-0.241,+0.002] | 0.05328 |
| ens_knn_turnover | -0.010 [-0.132,+0.111] | 0.8673 |
| sc_local_rms_A | -0.448 [-0.809,-0.086] | 0.01516 |
| sc_local_rel_rms | +0.049 [-0.188,+0.287] | 0.6835 |
| sc_local_between_rms_A | +0.270 [-0.009,+0.548] | 0.0579 |
| sc_local_bw_ratio | -0.095 [-0.271,+0.082] | 0.2916 |
| C_shared | 0.024/-0.010 | 0.194/+0.104 | 0.313/+0.199 | 0.381/+0.221 | 0.458/+0.166 |
| D_discord | 0.030/-0.011 | 0.094/-0.006 | 0.061/-0.048 | 0.130/-0.041 | 0.203/-0.102 |
| resid_z | 0.002/-0.016 | 0.183/+0.089 | 0.141/-0.007 | 0.261/+0.037 | 0.391/-0.043 |
| logBW | 0.397/+0.086 | 0.527/+0.322 | 0.521/+0.157 | 0.594/+0.322 | 0.686/+0.491 |

## 4. What this batch means (Tier 0 explanatory, in-sample, approximate internal side-chain geometry)

1. **Own-side-chain local displacement is dominated by conventional side-chain mobility, not a SLAE-specific angular signal.** `sc_local_rms_A` correlates +.840 with raw side-chain RMSF and +.625 with χ1 circular variance; normalized relative RMS correlates +.886 with raw side-chain RMSF and +.757 with χ1 circvar; with SLAE A the correlations are only +.175/+.196. Pure intra-residue side-chain pair-distance dispersion (which ignores overall orientation) is essentially unrelated to A (ρ=+.009, n=341). Thus SLAE angular-plasticity residual A is not primarily tracking simple internal side-chain shape expansion.

2. **SLAE-only residues do have higher local side-chain dispersion than other residues, but it is not specific to them.** SLAE-only mean local RMS .834 Å vs other .636 Å; relative RMS .447 vs .378; pair-distance RMS .103 vs .076 Å. Both-high residues are at least as high or higher (local .862 Å, relative .528, pairdist .074). ENS-only is near other (.641/.380). So local side-chain flexibility is associated with the high-tail groups generally, not a unique SLAE-only chemical-environment phenotype; with A overall ρ only .175 because both-high dominates the high-A/high-shape overlap.

3. **Within the small SLAE-only group, A tracks replica-persistent local side-chain geometry rather than total shape fluctuation.** A–local between/within ratio is +.591 in SLAE-only (n=19), +.503 in SLAE-only coil (n=11), +.275 in coil+exposed+polar (n=81), +.168 all coils, +.090 overall. Local RMS A correlations per protein are weak/inconsistent (DHFR+.191,RNase+.278,2pu9+.037); pairdist inconsistent (+.039,−.140,+.159). The SLAE-only subgroup association is hypothesis-compatible but underpowered/posthoc and does not survive as a specific exposed-polar/charged effect.

4. **Incremental models: internal shape adds modest out-of-sample signal over raw conventional covariates but not over explicit ENS backbone-neighbor geometry.** For SLAE A: B R².050/LOPO−.004; B+S .139/+.047; B+G .325/+.249; B+G+S .339/+.239 (no gain over G alone); B+G+E+S .359/+.206. For shared C: B−.010 → B+S+.104 → B+G+.199 → B+G+S+.221 (small +.022 LOPO over G alone) → full+.166. D remains non-generalizable (all LOPO negative). E and raw logBW do show internal-shape block gains over B (E B+S LOPO+.089 vs−.016; logBW B+S+.322 vs B+.086), but with G+E+S full model E drops to−.043 and logBW+.491; internal side-chain flexibility looks like a generic motion-amplitude correlate of raw ENS divergence, not a stable independent predictor of residual E once all geometry/token covariates enter. In the A B+G+S model ENS own-dihedral (+.557,p2.7e-17) and relative translation (+.290,p.00014) remain dominant explicit geometry correlates; raw side-chain RMSF conditional β+.623 and local RMS β−.448 have opposite signs (collinear/suppression, not causal).

5. **Overall conclusion of rounds17–18 SLAE-side tests and limits.** Neither approximate external radial chemical-environment dispersion nor internal/directional side-chain local-coordinate shape provides a specific, generalizable physical-input explanation of the SLAE-only coil/exposed-polar tail; both mostly overlap conventional mobility/exposure or generic replica-persistent motion, and neither improves on explicit ENS backbone-neighborhood geometry for SLAE A. This does not refute SLAE sensitivity to exact learned all-atom environment directions/energetics; our handcrafted proxies are coarse and same-trajectory in-sample. At this point further handcrafted in-sample feature stacking has diminishing returns; the decisive next evidence is either direct controlled perturbation of the archived SLAE/ENSEMBITS encoders (side-chain-only changes vs backbone shape changes) or independent-replica/force-field generalization once DHFR MD completes. Tier0 explanatory; no mechanism claim.
