# SLAE local all-atom environment dispersion and the coil/exposed-polar hypothesis (goal round 17, Tier 0 explanatory)

Date: 2027-01-02. Existing ATLAS P100 frames only; no new MD/training/external data. Approximate SLAE physical-input proxy from heavy-atom protein coordinates: for each residue/frame, element-type-resolved radial density (C,N,O,S; 0.5 Å triangular bins up to8 Å) of external heavy atoms within8 Å of any residue atom (own residue excluded), plus the set of neighbor residues having any heavy atom within8 Å. Dispersion over 300 frames decomposes into total relative RMS, replica within/between components and neighbor-set Jaccard turnover. This is a deliberate input-space approximation, not the exact SLAE learned embedding or full directional graph. Linked in-sample to corrected canonical A (`slae_angular_resid_z`), E, shared C, discordant D and raw covariates. Tier0 explanatory only.

## 1. Spearman correlations of local environment dispersion with SLAE/ENS scores and raw covariates

| Environment metric | SLAE A | ENS E | raw BW_z | shared C | discordant D | raw sidechain RMSF | raw CA RMSF | RSA |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| sla_env_rms_total | +0.144 | +0.171 | +0.118 | +0.195 | +0.010 | -0.383 | -0.394 | -0.739 |
| sla_env_rel_total | +0.179 | +0.094 | +0.403 | +0.156 | -0.055 | +0.829 | +0.885 | +0.826 |
| sla_env_rel_C | +0.190 | +0.096 | +0.392 | +0.165 | -0.061 | +0.828 | +0.872 | +0.823 |
| sla_env_rel_N | +0.216 | +0.075 | +0.310 | +0.170 | -0.108 | +0.755 | +0.799 | +0.743 |
| sla_env_rel_O | +0.173 | +0.091 | +0.361 | +0.153 | -0.044 | +0.767 | +0.830 | +0.773 |
| sla_env_rel_polar | +0.195 | +0.090 | +0.352 | +0.165 | -0.068 | +0.787 | +0.843 | +0.788 |
| sla_env_between_rms | +0.252 | +0.475 | +0.638 | +0.442 | +0.171 | +0.001 | +0.022 | -0.306 |
| sla_env_within_rms | +0.111 | +0.112 | +0.025 | +0.141 | -0.013 | -0.428 | -0.443 | -0.768 |
| sla_env_bw_ratio | +0.234 | +0.523 | +0.751 | +0.457 | +0.228 | +0.177 | +0.207 | -0.048 |
| sla_env_neighbor_jaccard_within | -0.217 | -0.183 | -0.409 | -0.227 | +0.036 | -0.514 | -0.501 | -0.295 |
| sla_env_neighbor_jaccard_between | -0.235 | -0.252 | -0.531 | -0.280 | -0.006 | -0.486 | -0.490 | -0.247 |
| sla_env_neighbor_turnover | +0.217 | +0.183 | +0.409 | +0.227 | -0.036 | +0.514 | +0.501 | +0.295 |
| sla_env_neighbor_between_drop | +0.190 | +0.298 | +0.647 | +0.288 | +0.079 | +0.284 | +0.313 | +0.050 |

## 2. Local environment dispersion by DSSP class and by canonical descriptive group

| Metric | helix mean | strand mean | coil mean | Kruskal p | eta² |
|---|---:|---:|---:|---:|---:|
| slae_angular_resid_z | 0.01706 | -0.0276 | 0.004051 | 0.8502 | 0.0003 |
| sla_env_rel_total | 0.2648 | 0.2392 | 0.3314 | 5.185e-24 | 0.2537 |
| sla_env_rel_polar | 0.42 | 0.3697 | 0.4875 | 9.946e-26 | 0.2790 |
| sla_env_rel_C | 0.2306 | 0.2092 | 0.2911 | 4.981e-23 | 0.2406 |
| sla_env_bw_ratio | 0.1861 | 0.2093 | 0.2116 | 0.09585 | 0.0135 |
| sla_env_neighbor_turnover | 0.1335 | 0.1301 | 0.1575 | 6.836e-05 | 0.0604 |
| sidechain_heavy_RMSF_A | 1.228 | 1.04 | 1.769 | 7.024e-15 | 0.1660 |
| CA_RMSF_A | 0.748 | 0.6385 | 1.191 | 1.53e-23 | 0.1997 |

| Group | n | SLAE A mean | SLAE-only n | env rel total | env rel polar | env bw ratio | neighbor turnover |
|---|---:|---:|---:|---:|---:|---:|---:|
| ENS_only | 18 | -0.659 | 0 | 0.2840 | 0.4447 | 0.2559 | 0.1349 |
| SLAE_only | 19 | +1.328 | 19 | 0.2968 | 0.4666 | 0.1824 | 0.1482 |
| both_high | 20 | +1.763 | 0 | 0.3374 | 0.4940 | 0.3365 | 0.1692 |
| other | 336 | -0.145 | 0 | 0.2857 | 0.4329 | 0.1940 | 0.1423 |

### Within coil / exposed-polar contexts: Spearman of env metrics with SLAE A

| Context | n | env rel total | env rel polar | env rel C | env bw ratio | neighbor turnover | raw sidechain RMSF |
|---|---:|---:|---:|---:|---:|---:|---:|
| coil | 179 | +0.086 | +0.125 | +0.093 | +0.367 | +0.196 | +0.094 |
| coil_exposed_polar | 81 | -0.109 | +0.034 | -0.110 | +0.276 | +0.135 | -0.051 |
| SLAE_only | 19 | +0.105 | +0.014 | +0.160 | +0.377 | +0.047 | +0.075 |
| SLAE_only_coil | 11 | +0.182 | -0.109 | +0.155 | +0.464 | -0.173 | +0.055 |
| all | 393 | +0.179 | +0.195 | +0.190 | +0.234 | +0.217 | +0.172 |

Per-protein Spearman of SLAE A with `sla_env_bw_ratio` (all residues / coil only):

| Protein | all rho (n) | coil rho (n) |
|---|---:|---:|
| 3dau_A | +0.190 (159) | +0.235 (76) |
| 7rsa_A | +0.397 (124) | +0.585 (56) |
| 2pu9_A | +0.230 (110) | +0.323 (47) |

## 3. Incremental variance beyond conventional raw mobility/exposure/structure and explicit ENS backbone-neighbor geometry

OLS with protein FE, complete cases n=377 (raw sidechain RMSF missing16), HC3 descriptive; standardized predictors; LOPO leave-one-protein-out CV R². Baseline B = CA RMSF, raw sidechain RMSF, RSA, DSSP H/E. Blocks add five env metrics (E) or five explicit ENS input-geometry metrics (G).

| Outcome | Baseline R² | Baseline LOPO | +env R² | +env LOPO | +ENSgeo R² | +ENSgeo LOPO | +both R² | +both LOPO |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| slae_angular_resid_z | 0.050 | -0.004 | 0.201 | +0.072 | 0.325 | +0.249 | 0.347 | +0.206 |
| C_shared | 0.024 | -0.010 | 0.346 | +0.068 | 0.313 | +0.199 | 0.433 | +0.142 |
| D_discord | 0.030 | -0.011 | 0.129 | -0.079 | 0.061 | -0.048 | 0.188 | -0.055 |
| resid_z | 0.002 | -0.016 | 0.348 | -0.029 | 0.141 | -0.007 | 0.360 | -0.045 |
| logBW | 0.397 | +0.086 | 0.660 | +0.547 | 0.521 | +0.157 | 0.674 | +0.514 |

### Standardized coefficients for SLAE A in +both model (per SD; HC3 CI)

| Predictor | beta [95% CI] | p |
|---|---:|---:|
| CA_RMSF_A | -0.859 [-1.171,-0.547] | 6.96e-08 |
| sidechain_heavy_RMSF_A | +0.172 [-0.066,+0.409] | 0.1561 |
| rsa_median | -0.177 [-0.410,+0.056] | 0.1375 |
| dssp_H_occ | +0.165 [+0.045,+0.285] | 0.006824 |
| dssp_E_occ | +0.045 [-0.079,+0.168] | 0.4798 |
| sla_env_rel_total | +1.078 [-0.419,+2.575] | 0.1582 |
| sla_env_rel_polar | +0.036 [-0.284,+0.357] | 0.8243 |
| sla_env_rel_C | -0.689 [-1.974,+0.597] | 0.2935 |
| sla_env_bw_ratio | +0.032 [-0.111,+0.176] | 0.66 |
| sla_env_neighbor_turnover | +0.077 [-0.057,+0.212] | 0.2613 |
| ens_rot_rms | -0.036 [-0.174,+0.102] | 0.6104 |
| ens_trans_rms_A | +0.287 [+0.112,+0.463] | 0.001316 |
| ens_own_dih_rms | +0.520 [+0.377,+0.664] | 1.209e-12 |
| ens_nb_dih_rms | -0.128 [-0.252,-0.005] | 0.04113 |
| ens_knn_turnover | -0.053 [-0.181,+0.075] | 0.4147 |

## 4. What this batch means (Tier 0 explanatory; approximate radial environment proxy)

1. **Total relative external-environment dispersion is largely a conventional mobility/exposure composite, not a SLAE-specific chemical signal.** `sla_env_rel_total` correlates +.885 with raw CA RMSF, +.829 with raw sidechain RMSF and +.826 with RSA; its Spearman with SLAE A is only +.179 (raw sidechain RMSF itself +.172). It is lowest in helix (.265) and highest in coil (.331), but SLAE-only coil/exposed-polar residues do not show a distinct environment extreme: SLAE-only mean rel-total .297 vs other .286 (both-high higher .337). Within coils A–rel_total is only +.086; coil+exposed+polar is −.109, and charged vs non-charged coils have nearly identical mean A (.001 vs .005).

2. **But replica-persistent all-atom environment differences track the ENS raw divergence and shared component.** `sla_env_bw_ratio` (between-replica RMS / within-replica RMS of the external chemical environment fingerprint) correlates raw BW_z +.751, ENS E +.523, shared C +.457, SLAE A +.234 and D +.228. Absolute between-replica env RMS correlates BW_z +.638/E +.475/C +.442/A +.252. Thus all-atom environments also show persistent replica differences at sites of high ENS latent divergence; this strengthens the view that replica-persistent geometry is not only an ENS input artifact. Same trajectories are still used, so not independent data.

3. **Within coils, SLAE A modestly tracks persistent external-environment dispersion, but without exposed-polar/charged specificity.** A–env_bw_ratio rho is +.367 in all coils (n179), +.276 in coil+exposed+polar (n81), and +.377 in the 19 SLAE-only residues (+.464 in 11 SLAE-only coils); per-protein coil correlations are all positive (DHFR +.235, RNase +.585, 2pu9 +.323) though modest. This is hypothesis-compatible for a generic coil/all-atom environment component but does not localize to exposed polar or charged chemistry. Small n for SLAE-only coils (11) is underpowered and posthoc.

4. **Incremental models: environment block adds some out-of-sample signal for A over raw conventional covariates, but explicit ENS backbone-neighbor geometry is stronger and largely subsumes it.** Baseline proteinFE + CA RMSF + sidechain RMSF + RSA + DSSP gives SLAE A R² .050, LOPO −.004; +env block R² .201, LOPO +.072; +ENS explicit geometry R² .325, LOPO +.249; +both R² .347, LOPO +.206 (no LOPO gain over ENS alone). For C baseline .024/−.010; +env .346/+.068; +ENSgeo .313/+.199; both .433/+.142. For raw logBW baseline .397/+.086; +env .660/+.547; +ENSgeo .521/+.157; both .674/+.514. For D env .129/−.079 and for E .348/−.029: no cross-protein generalization. In the A +both model, ENS own-dihedral RMS (+.520, p=1.2e-12) and relative translation RMS (+.287, p=.0013) carry robust conditional coefficients; env relative-total/C coefficients are large with opposite signs and wide CIs (collinear, non-significant), so no independent environment effect on A survives alongside explicit ENS geometry.

5. **Reading and limits.** Our approximate all-atom radial environment fingerprint does not reveal a distinct SLAE-only exposed-polar chemical-environment axis; most of its relative variation is conventional mobility/exposure. It does reveal replica-persistent all-atom differences shared with ENS raw divergence, and a modest generic coil association with A. This does **not** refute SLAE sensitivity to side-chain rotamer/directional local geometry: the fingerprint omits direction, atom-pair angular geometry, and own-residue internal side-chain shape, and is not the learned SLAE embedding. If pursued, next tests should target internal side-chain shape/rotamer geometry and, if feasible, controlled SLAE latent perturbation with side-chain-only changes; otherwise move to independent-replica/force-field generalization of the robust between-replica backbone geometry finding. All results Tier 0 explanatory, in-sample, no new MD/training/external data, no mechanism claim.
