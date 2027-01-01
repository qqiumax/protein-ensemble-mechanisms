# Explicit ENSEMBITS input-space geometry of the helix-backbone hypothesis (goal round 16, Tier 0 explanatory)

Date: 2027-01-02. No new MD, no new checkpoints, no retraining, no external data. Reconstructed the literal per-frame ENSEMBITS descriptor with the official archived implementation (`ensembits.descriptor._descriptor`, checkpoint config `dihedral_convention=iupac`, chain-break cutoff 2.5 Å) from existing P100 N/CA/C backbones of R1–R3 (300 frames per protein). Descriptor per residue per frame = K=16 Cα-nearest residues (self +15), each relative frame T_r⁻¹T_j flattened to 9 rotation +3 translation entries (Å) followed by that neighbor's own φ/ψ sin/cos (4), total256 dims. Self slot rotation identity max error and translation max abs are in QC JSON. We then quantified local descriptor dispersion across frames and linked it to corrected canonical ENSEMBITS raw BW_z, residual E (`resid_z`), SLAE residual A (`slae_angular_resid_z`), shared C and discordant D. All associations are observational in-sample; Tier 0 explanatory, not mechanism.

QC self-slot rotation max error=4.8e-07; self translation max abs=0. n=393 residues.

## 1. Spearman correlations of explicit input-space geometry with ENSEMBITS/SLAE scores and raw CA RMSF

| Input-space metric | raw BW_z | ENS residual E | SLAE residual A | C shared | D discordant | raw CA RMSF |
|---|---:|---:|---:|---:|---:|---:|
| ens_all_rms | +0.446 | +0.320 | +0.324 | +0.376 | -0.010 | +0.459 |
| ens_rot_rms | +0.457 | +0.192 | +0.159 | +0.197 | +0.025 | +0.526 |
| ens_trans_rms_A | +0.440 | +0.323 | +0.328 | +0.381 | -0.011 | +0.443 |
| ens_own_dih_rms | +0.312 | +0.117 | +0.277 | +0.230 | -0.116 | +0.597 |
| ens_nb_dih_rms | +0.201 | +0.110 | +0.060 | +0.099 | +0.046 | +0.382 |
| ens_knn_turnover | +0.357 | +0.135 | +0.138 | +0.149 | +0.001 | +0.478 |
| ens_knn_jaccard_within | -0.357 | -0.135 | -0.138 | -0.149 | -0.001 | -0.478 |
| ens_knn_jaccard_between | -0.488 | -0.206 | -0.154 | -0.202 | -0.052 | -0.487 |
| ens_knn_between_drop | +0.693 | +0.284 | +0.142 | +0.245 | +0.133 | +0.448 |
| ens_between_rot_rms | +0.887 | +0.540 | +0.262 | +0.477 | +0.234 | +0.452 |
| ens_within_rot_rms | +0.351 | +0.115 | +0.130 | +0.134 | -0.019 | +0.505 |
| ens_rot_bw_ratio | +0.892 | +0.571 | +0.270 | +0.503 | +0.250 | +0.389 |
| ens_between_trans_rms_A | +0.863 | +0.559 | +0.300 | +0.515 | +0.216 | +0.441 |
| ens_within_trans_rms_A | +0.351 | +0.264 | +0.313 | +0.337 | -0.055 | +0.421 |
| ens_trans_bw_ratio | +0.878 | +0.549 | +0.253 | +0.484 | +0.250 | +0.399 |
| ens_between_dih_rms | +0.802 | +0.485 | +0.201 | +0.409 | +0.237 | +0.492 |
| ens_within_dih_rms | +0.149 | +0.072 | +0.060 | +0.075 | +0.013 | +0.380 |
| ens_dih_bw_ratio | +0.874 | +0.549 | +0.237 | +0.467 | +0.262 | +0.398 |

`ens_knn_turnover` = 1 − within-replica mean pairwise Jaccard of the K=16 neighbor index set; `ens_knn_between_drop` = within Jaccard − between-replica Jaccard. `ens_nb_dih_rms` covers φ/ψ of the 15 non-self neighbor slots; `ens_own_dih_rms` covers the residue's own φ/ψ at self slot.

## 2. Input-space dispersion and residuals by DSSP class

| Metric | helix (n=116) mean | strand (n=98) mean | coil (n=179) mean | Kruskal p | eta² |
|---|---:|---:|---:|---:|---:|
| resid_z | 0.006907 | -0.01658 | 0.004599 | 0.9867 | 0.0001 |
| BW_z | 2.379 | 2.304 | 2.62 | 0.08208 | 0.0071 |
| ens_rot_rms | 0.4471 | 0.4299 | 0.4737 | 1.109e-16 | 0.1964 |
| ens_between_rot_rms | 0.07083 | 0.0697 | 0.08092 | 0.003763 | 0.0221 |
| ens_within_rot_rms | 0.4405 | 0.4231 | 0.4654 | 2.624e-18 | 0.2095 |
| ens_rot_bw_ratio | 0.16 | 0.1627 | 0.1722 | 0.2077 | 0.0058 |
| ens_trans_rms_A | 3.279 | 3.231 | 3.518 | 1.247e-08 | 0.0977 |
| ens_between_trans_rms_A | 0.5245 | 0.5187 | 0.6337 | 0.008996 | 0.0278 |
| ens_within_trans_rms_A | 3.229 | 3.179 | 3.444 | 6.364e-09 | 0.0971 |
| ens_trans_bw_ratio | 0.1609 | 0.1606 | 0.1802 | 0.1487 | 0.0124 |
| ens_between_dih_rms | 0.06489 | 0.06365 | 0.08457 | 1.503e-05 | 0.0619 |
| ens_within_dih_rms | 0.3851 | 0.3801 | 0.4517 | 2.83e-17 | 0.1848 |
| ens_dih_bw_ratio | 0.1683 | 0.1662 | 0.1848 | 0.2298 | 0.0113 |
| ens_own_dih_rms | 0.1121 | 0.1552 | 0.248 | 3.474e-36 | 0.2486 |
| ens_nb_dih_rms | 0.4027 | 0.3967 | 0.471 | 4.188e-16 | 0.1743 |
| ens_knn_turnover | 0.122 | 0.1009 | 0.1365 | 4.43e-07 | 0.0768 |
| CA_RMSF_A | 0.748 | 0.6385 | 1.191 | 1.53e-23 | 0.1997 |

Group means for descriptive canonical groups (not reified as phenotypes):

| Group | n | ENS E mean | raw BW_z median | ens_rot_rms | ens_trans_rms_A | ens_own_dih_rms | ens_nb_dih_rms | ens_knn_turnover |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ENS_only | 18 | +1.604 | 3.369 | 0.4410 | 3.2970 | 0.1291 | 0.4447 | 0.1154 |
| SLAE_only | 19 | -0.520 | 1.609 | 0.4642 | 3.4779 | 0.2283 | 0.4419 | 0.1314 |
| both_high | 20 | +1.766 | 5.574 | 0.4850 | 3.6542 | 0.3385 | 0.4635 | 0.1477 |
| other | 336 | -0.162 | 1.817 | 0.4533 | 3.3577 | 0.1761 | 0.4292 | 0.1218 |

Between-replica vs within-replica input-geometry dispersion by descriptive group (resolving why ENS-only is elevated without higher total flexibility):

| Group | n | between rot RMS | within rot RMS | rot B/W ratio | between trans RMS (Å) | within trans RMS (Å) | trans B/W ratio | between dih RMS | within dih RMS | dih B/W ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ENS_only | 18 | 0.09572 | 0.4292 | 0.2216 | 0.725 | 3.209 | 0.2231 | 0.09984 | 0.4188 | 0.2355 |
| SLAE_only | 19 | 0.06713 | 0.4588 | 0.1448 | 0.4891 | 3.439 | 0.1416 | 0.06347 | 0.4272 | 0.1477 |
| both_high | 20 | 0.13 | 0.4653 | 0.28 | 1.01 | 3.495 | 0.2878 | 0.1303 | 0.4385 | 0.2912 |
| other | 336 | 0.07123 | 0.4468 | 0.1577 | 0.5433 | 3.302 | 0.1613 | 0.06933 | 0.4117 | 0.1667 |

## 3. Within-secondary-structure Spearman: does dispersion track residuals in helices vs coils?

| Metric | helix→E | helix→logBW | strand→E | coil→E | coil→logBW |
|---|---:|---:|---:|---:|---:|
| ens_rot_rms | +0.131 | +0.437 | -0.007 | +0.370 | +0.532 |
| ens_trans_rms_A | +0.183 | +0.301 | +0.314 | +0.398 | +0.466 |
| ens_own_dih_rms | -0.032 | +0.091 | +0.042 | +0.332 | +0.512 |
| ens_nb_dih_rms | +0.022 | +0.037 | +0.051 | +0.248 | +0.279 |
| ens_knn_turnover | +0.064 | +0.291 | +0.208 | +0.123 | +0.263 |
| ens_all_rms | +0.185 | +0.314 | +0.302 | +0.401 | +0.473 |
| CA_RMSF_A | -0.018 | +0.297 | -0.165 | +0.061 | +0.452 |

## 4. How much of ENSEMBITS residual / raw continuous divergence is accounted for by explicit input geometry?

Standardized predictors; protein FE; HC3 descriptive. LOPO = leave-one-protein-out CV R². Baseline = protein FE + raw CA RMSF. Input model adds the five explicit input-space dispersion metrics. n=393.

| Outcome | Baseline R² | Baseline LOPO | +input geometry R² | +input geometry adjusted R² | +geometry LOPO |
|---|---:|---:|---:|---:|---:|
| resid_z | 0.000 | -0.001 | 0.136 | 0.118 | +0.045 |
| logBW | 0.394 | +0.110 | 0.518 | 0.508 | +0.169 |
| slae_angular_resid_z | 0.002 | +0.002 | 0.316 | 0.302 | +0.268 |
| C_shared | 0.000 | -0.000 | 0.308 | 0.294 | +0.236 |
| D_discord | 0.003 | +0.002 | 0.048 | 0.028 | -0.015 |

### Within helix-dominant residues: ENS-only (n=12) vs other helix residues (n=104), two-sided Mann–Whitney (descriptive)

| Metric | ENS-only mean | ENS-only median | other helix mean | other helix median | p |
|---|---:|---:|---:|---:|---:|
| ens_rot_rms | 0.4478 | 0.4468 | 0.447 | 0.4482 | 0.7822 |
| ens_between_rot_rms | 0.1038 | 0.107 | 0.06703 | 0.0561 | 0.0004 |
| ens_within_rot_rms | 0.4345 | 0.4411 | 0.4412 | 0.4434 | 0.4172 |
| ens_rot_bw_ratio | 0.2386 | 0.2481 | 0.1509 | 0.131 | 0.0001329 |
| ens_trans_rms_A | 3.338 | 3.356 | 3.272 | 3.289 | 0.4823 |
| ens_between_trans_rms_A | 0.7645 | 0.7705 | 0.4968 | 0.4262 | 0.0007331 |
| ens_within_trans_rms_A | 3.242 | 3.272 | 3.228 | 3.239 | 0.7961 |
| ens_trans_bw_ratio | 0.2334 | 0.2459 | 0.1526 | 0.1304 | 0.0002826 |
| ens_between_dih_rms | 0.1123 | 0.1219 | 0.05942 | 0.05315 | 9.099e-06 |
| ens_within_dih_rms | 0.4402 | 0.4375 | 0.3787 | 0.3894 | 0.003264 |
| ens_dih_bw_ratio | 0.2583 | 0.2843 | 0.158 | 0.1374 | 0.0001778 |
| ens_knn_jaccard_within | 0.8789 | 0.8772 | 0.8779 | 0.875 | 0.9026 |
| ens_knn_jaccard_between | 0.8484 | 0.866 | 0.8627 | 0.8692 | 0.5648 |
| BW_z | 4.746 | 4.252 | 2.106 | 1.709 | 9.099e-06 |
| CA_RMSF_A | 0.882 | 0.8276 | 0.7326 | 0.666 | 0.02485 |

### Per-protein Spearman of E and logBW with between/within input-geometry dispersion

| Protein | E–between rot | E–within rot | E–rot B/W ratio | E–between trans | E–between dih | logBW–between rot | logBW–rot B/W ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3dau_A | +0.600 | +0.055 | +0.690 | +0.557 | +0.461 | +0.757 | +0.788 |
| 7rsa_A | +0.829 | +0.200 | +0.842 | +0.801 | +0.741 | +0.888 | +0.882 |
| 2pu9_A | +0.715 | +0.117 | +0.719 | +0.711 | +0.539 | +0.852 | +0.842 |

### Standardized coefficients for E and logBW in final input-geometry model (per SD; HC3 CI)

| Predictor | E beta [CI], p | logBW beta [CI], p |
|---|---:|---:|
| ens_rot_rms | +0.053 [-0.128,+0.235], p=0.5655 | +0.038 [-0.029,+0.106], p=0.2621 |
| ens_trans_rms_A | +0.333 [+0.167,+0.498], p=8.147e-05 | +0.144 [+0.079,+0.209], p=1.417e-05 |
| ens_own_dih_rms | +0.257 [+0.130,+0.385], p=7.805e-05 | +0.127 [+0.075,+0.179], p=1.639e-06 |
| ens_nb_dih_rms | -0.072 [-0.204,+0.060], p=0.2861 | -0.026 [-0.081,+0.029], p=0.3583 |
| ens_knn_turnover | -0.064 [-0.188,+0.059], p=0.3082 | -0.006 [-0.051,+0.040], p=0.8113 |
| CA_RMSF_A | -0.290 [-0.432,-0.149], p=5.603e-05 | -0.037 [-0.093,+0.019], p=0.1929 |

## 5. What this batch means (Tier 0 explanatory; in-sample discovery data only)

1. **Raw ENSEMBITS latent divergence is grounded in its literal input geometry.** Raw BW_z correlates +.887 with between-replica RMS separation of relative neighbor-frame rotations, +.863 with relative translation separation (Å), and +.802 with neighbor φ/ψ separation. It is much more related to between-replica geometry separation than within-replica dispersion (rot .351, trans .351, dih .149). Because BW_z itself is a latent between-replica/within-replica contrast, this is expected architecturally but confirms it is not arbitrary latent noise: replicas with systematically different local backbone-neighborhood frames produce higher continuous latent divergence.

2. **In helices, ENS residual is dominantly a between-replica/persistent geometry signal beyond modest local mobility differences.** Helix-dominant residues as a whole are less flexible than coils by descriptor dispersion (own-dihedral RMS .112 vs .248; CA RMSF .748 vs1.191 Å), and E/BW show no global helix bias. But within helix-dominant residues, E correlates +.586 with between-replica relative-frame rotation RMS (vs +.007 with within-replica rotation), +.587 with between-replica translation RMS (vs +.125 within), and +.509 with between-replica neighbor-dihedral RMS. The corresponding between/within ratios correlate +.630/+.631/+.590 with E in helices. Among helices, ENS-only residues (n=12) have higher between-replica rotation (.1038 vs .0670), translation (.7645 vs .4968 Å) and dihedral (.1123 vs .0594) separation than other helix residues (two-sided p=.0004/.00073/9.1e-6), while within-replica rotation (.4345 vs .4412, p=.417) and translation (3.2420 vs3.2278 Å, p=.796) are indistinguishable. Within-replica neighbor dihedral is modestly higher (.4402 vs .3787, p=.0033), and raw CA RMSF is slightly higher (.882 vs .733 Å, p=.0249, still below coil mean1.191 Å); the between-replica effects and ratios are stronger than these within-replica mobility differences (ratios p=.00013/.00028/.00018).

3. **This gives a concrete representation-level reading of the helix nuance:** ENSEMBITS’ helix-selective extreme is enriched for sites where replicas adopt distinct but internally persistent local helical backbone-neighborhood geometries (relative frame orientation/translation and neighbor dihedrals), despite low absolute CA mobility relative to coils. It is not 'helices are simply more flexible'. It is compatible with replica-specific local backbone substates or persistent sampling offsets; the present three-replica design cannot tell functional substates from simulation/force-field replica drift. RNase A has the largest individual between-replica ratios, and earlier RNase global relaxation drift is a relevant alternative for part of that protein-specific component.

4. **Shared C and SLAE A also track explicit ENS backbone-neighborhood geometry, but D does not.** Input-geometry model with raw CA RMSF baseline explains E R² .136 (LOPO +.045), raw logBW R² .518 (LOPO +.169, baseline .394/+.110), SLAE A R² .316 (LOPO +.268), shared C R² .308 (LOPO +.236), but D only R² .048 (LOPO −.015). Conditional coefficients for E/logBW are dominated by translation RMS and own-dihedral RMS (E beta +.333/+.257; logBW +.144/+.127), not rotation RMS once correlated terms included. The strong A/C association is interesting: SLAE angular plasticity and the shared signal partly track the same explicit ENS backbone-neighborhood geometry, consistent with a genuine shared conformational-geometry component in C rather than only same-encoder tokens. It does not prove physical causality or function; A also relates to within-replica translation/dihedral motion, so encoder-specific response remains possible. D is again orthogonal/unexplained by ENS input geometry.

5. **Status:** Tier 0 explanatory, in-sample 393 residues, no new MD/retraining/external data. The result sharpens the helix-backbone side of the modality hypothesis from speculation to literal input-space association; next decisive step is the SLAE all-atom 8 Å environment audit to test the coil/exposed-polar side, then independent-replica/forcefield generalization. The ENS-only helix list is descriptive (n=12); do not reify individual residues or claim allostery/function.
