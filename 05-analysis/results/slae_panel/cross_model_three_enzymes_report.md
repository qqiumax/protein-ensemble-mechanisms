# Cross-model validation of continuous ENSEMBITS latent residuals using SLAE plasticity in three new enzymes

Date: 2027-01-01. This analysis used only existing ATLAS v2 P100 frames; no new MD result is involved. ENSEMBITS continuous latent residual and SLAE base-autoencoder angular-plasticity residual were computed independently from their respective pretrained representations, both after the same within-protein conventional-covariate adjustment (log local Cα RMSF, χ1 zero-filled, has-χ1, RSA). They are different models and different inputs (backbone-ensemble geometry vs all-atom chemical environment); they are not two outputs of one latent. Both read the same trajectories, so this is cross-representation convergence, not experimental independence.

## Full-trajectory residue-level convergence

| Protein | n residues | SLAE angular residual z vs ENSEMBITS residual z: Spearman (residue-bootstrap 95% CI) | vs `BW_z`: Spearman (95% CI) | SLAE angular-disp replica pairwise ρ |
|---|---:|---:|---:|---:|
| E. coli DHFR `3dau_A` | 159 | **+0.321** (0.175–0.453) | +0.289 (0.140–0.429) | 0.927/0.923/0.914 |
| FTR catalytic chain `2pu9_A` | 110 | **+0.355** (0.158–0.525) | +0.375 (0.187–0.549) | 0.857/0.803/0.726 |
| Bovine RNase A `7rsa_A` | 124 | **+0.394** (0.231–0.535) | +0.379 (0.209–0.528) | 0.725/0.631/0.744 |

All three full-trajectory correlations are positive with bootstrap CIs excluding zero. The SLAE angular-dispersion measurement is reproducible across independent replicas, strongest in DHFR and more moderately in RNase/2pu9. SLAE raw angular plasticity still correlates with conventional flexibility (e.g. Cα RMSF ρ≈0.62–0.75 across proteins), so the residualization is necessary; the cross-model convergence concerns the residual components.

## Window-resolved convergence

For every 20 ns overlapping window (17 per protein), SLAE embeddings were recomputed on the identical frames, log angular plasticity was residualized on window Cα RMSF + χ1/RSA, and correlated with the frozen ENSEMBITS window residual z across residues.

| Protein | Window × residue observations | Overall Spearman | Positive windows | Per-window Spearman range |
|---|---:|---:|---:|---:|
| DHFR | 2,703 | **+0.231** | 17/17 | +0.041 to +0.374 |
| `2pu9_A` | 1,870 | **+0.250** | 17/17 | +0.082 to +0.440 |
| RNase A | 2,108 | **+0.291** | 17/17 | +0.206 to +0.501 |

The coupling is positive at every time window in all three proteins. Window-row correlations are descriptive (overlapping windows/residues are not independent), but the direction and magnitude are consistent across proteins and time.

## Where the signals converge

- DHFR: SLAE residual highlights Gly121, Thr123, Ser148–150, His149, Ala143, Asn23 and others overlapping the Met20-end/FG/C-terminal ENSEMBITS regions; temporal profiles differ in detail, so the representations are complementary rather than identical.
- `2pu9_A`: SLAE top residuals include Lys2, Cys80 (z≈2.23), Glu77 (≈2.23), Thr3 (≈1.91), Cys78 (≈1.90) and Ser108, overlapping the ENSEMBITS Glu77–Cys80 cluster. Thus the apo-cluster plasticity is seen by both representations, although CPU geometry shows it is cofactor-free/free-thiol rather than native oxidized/holo redox chemistry.
- RNase A: SLAE top residuals include Ser15, Gln28, Asp14, Ser18, Ser16, Ser90 and Gln101, overlapping many ENSEMBITS hotspot residues. SLAE raw angular dispersion is also correlated with ENSEMBITS `BW_z` (ρ≈+0.435 vs residual-z +0.309) before/after adjustment respectively.

## Tier 1 assessment for the continuous residual candidate

The project's methods require four conditions for Tier 1:

1. Sampling/split stability: met for continuous ENSEMBITS `BW_z` via independent split seeds; SLAE replica rankings are reproducible but lower in RNase/2pu9.
2. Not fully explained by obvious trivial covariates: local Cα RMSF, χ1, RSA, raw φψ circular variance and residue-type/terminal checks were performed. Raw φψ variance overlaps weakly/non-positively; residue-type Kruskal tests were non-significant after exploratory inspection (DHFR p≈0.95, RNase p≈0.087, 2pu9 p≈0.86), though RNase eta²≈0.21 warrants caution. Embedding-norm/token-frequency controls are not exhaustive.
3. At least one relatively independent orthogonal readout agrees: met for the continuous residual candidate by independently pretrained SLAE residual plasticity, as explicitly allowed by the project criteria (SLAE orthogonal residual).
4. At least two proteins/independent datasets same direction with effect sizes/CIs: met in three different non-homologous enzymes, full-trajectory Spearman 0.321/0.355/0.394 with CIs excluding zero, and all 51 window correlations positive.

**Decision:** the **continuous ENSEMBITS latent residual candidate** can be promoted from Tier 0 to **Tier 1 — candidate signal** for measurement-level cross-representation convergence. This is not Tier 2 and does not say mechanism, causality or function. The rDET→`BW_z` association remains partly circular and is not used for this promotion. DHFR temporal-wave confirmation, 2pu9 redox function, and model-overlap/fold-familiarity risks remain separate open issues.
