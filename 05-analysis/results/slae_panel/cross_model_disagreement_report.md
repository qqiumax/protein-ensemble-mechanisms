# Where ENSEMBITS and SLAE disagree: an off-trail exploratory analysis (corrected χ1 canonical report)

Date: 2027-01-01 (refreshed after the χ1 axis-bug correction). This file overwrites the pre-correction numeric text. CPU-only secondary analysis of already-computed corrected full-P100 residuals in DHFR, RNase A and `2pu9_A`; independent DHFR CUDA MD was not involved. This is a new **Tier 0 exploratory** direction, not part of the Tier 1 confirmation package. Thresholds (z>1 etc.) are descriptive and chosen for interpretation, not validated cutoffs.

## Question

The Tier 1 result asked where two representations agree. Here we ask the complement: after each model is adjusted for its conventional covariates, where do their standardized residual rankings diverge, and is the disagreement structured?

For every residue define:

- `ENS_resid_z`: ENSEMBITS continuous-latent residual z after log window/full local Cα RMSF, corrected χ1, has-χ1 and RSA;
- `SLAE_resid_z`: SLAE angular-plasticity residual z after the same covariates;
- signed discordance `D = ENS_resid_z − SLAE_resid_z` (positive = ENS-selective, negative = SLAE-selective);
- groups: both-high (`ENS>1 and SLAE>1`), ENS-only (`ENS>1 and SLAE<0`), SLAE-only (`SLAE>1 and ENS<0`), other.

All numbers below come from corrected canonical outputs (`cross_model_disagreement_per_residue.csv`, `cross_model_disagreement_summary.json`, `cross_model_temporal_disagreement_summary.json`, corrected `conventional_covariates/*.csv`). Old pre-correction counts, correlations and mobility means are superseded.

## 1. Disagreement is large in rank space

| Protein | n | Raw `BW_z` vs raw SLAE angular z, ρ | Residual ρ | Residual ρ² (rank-shared %) |
|---|---:|---:|---:|---:|
| DHFR | 159 | +0.474 | +0.274 | ≈7.5% |
| RNase A | 124 | +0.435 | +0.390 | ≈15.2% |
| `2pu9_A` | 110 | +0.407 | +0.374 | ≈14.0% |

Most standardized residual rank variance is not shared. Across all 393 residues (corrected groups): 20 are both-high, **18 ENS-only**, **19 SLAE-only**, and 336 other. Top-decile membership overlap is also limited: DHFR only 1/15 (Jaccard 0.034), RNase 6/12 (0.333), `2pu9_A` 5/11 (0.294). Averaging the two models therefore changes the priority list; it is not a cosmetic denoising.

## 2. The two selective groups differ on raw observables, but the corrected picture is weaker and more mixed than the pre-correction text

Pooled group means (descriptive; the three proteins contribute different numbers). χ1 circular variance is the corrected per-residue time-series value from `conventional_covariates/*.csv`; raw φ+ψ CV is from the raw-dihedral audit (6 terminal residues missing, n=387); L0 agreement is the minimum half-set agreement from the token-stability tables:

| Group | n | Mean Cα RMSF Å | Mean corrected χ1 circvar | Mean RSA | Mean raw φ+ψ CV sum | Mean L0 half-set agreement |
|---|---:|---:|---:|---:|---:|---:|
| Both-high | 20 | 0.953 | 0.257 | 0.363 | 0.903 | 0.665 |
| ENS-only | 18 | 0.825 | 0.169 | 0.355 | 0.949 | 0.800 |
| SLAE-only | 19 | 0.884 | 0.179 | 0.381 | 0.931 | 0.589 |
| Other | 336 | 0.928 | 0.195 | 0.298 | 0.942 | 0.712 |

Corrected χ1 circular variance is highest in both-high (0.257) and is **not** elevated in SLAE-only (0.179) relative to ENS-only (0.169) or other (0.195). The corrected raw χ2/χ3 amplitude/occupancy re-audit (`audit_sidechain_torsions.py`; χ1 positive control matches corrected covariates to 4.77e-7) gives an exploratory pooled signal for longer torsions in SLAE-only: χ2 circular variance 0.440 (n=15) vs ENS-only 0.311 (n=13) / other 0.317 (n=207), with both-high also high at 0.444 (n=12); χ3 0.722 (n=9) vs ENS-only 0.470 (n=4) / other 0.585 (n=80), both-high 0.590 (n=5). Normalized rotamer occupancy entropy shows the same ordering: χ2 SLAE-only 0.610 vs ENS-only 0.464 / other 0.485 / both-high 0.637; χ3 0.859 vs 0.586 / 0.749 / 0.792. But bootstrap CIs for SLAE-only minus ENS-only and minus other include zero for χ2 and χ3 amplitude, both-high is equally wide/even for χ2, DHFR reverses for χ2 (ENS 0.432 > SLAE 0.382), RNase drives the pooled elevation, χ3 n is tiny, and the raw torsions correlate mainly with raw sidechain mobility/exposure and only weakly with model residuals. Details: `sidechain_torsion_audit.md`. **Matched-control/covariate-adjusted reanalysis (section 8) further shows that this pooled longer-torsion signal is largely explained by conventional raw sidechain mobility/exposure/residue type and is not established as a group-specific increment.** The χ1 *transition-rate* results (raw rotamer transition table, independent of the covariate bug) found similar χ1 flip rates in ENS-only and SLAE-only and near-zero correlations with residuals.

Pooled signed `D` (Spearman) is nearly unrelated to local Cα RMSF (−0.056), corrected χ1 variance (−0.054), has-χ1 (−0.006), RSA (−0.078), raw φ+ψ variance (−0.005), L0 half-set agreement (+0.057) or raw sidechain-heavy RMSF (−0.121). Thus the ENS-vs-SLAE disagreement is **not simply one model seeing flexibility, termini, exposure or token instability**. Correlations with each model's own residual, or raw SLAE dispersion, are partly built into `D` and are not interpreted as discovery.

### ENS-high / SLAE-low: backbone-visible, chemical-angle-silent heterogeneity

Corrected ENS-only membership is mixed rather than uniformly buried:

- **DHFR (8):** Ile5, His45, Val78, Asp79, Pro89, Ile94, Ile115, Asp131. Buried hydrophobic examples remain, e.g. Ile5 (RSA≈0.04; ENS residual z +2.46, SLAE −0.39) and Ile94 (RSA≈0.08; +2.25, −0.47).
- **`2pu9_A` (4):** Pro71, Met72, Glu74, Arg75. Met72 is buried (RSA≈0.015; ENS z +2.17, SLAE −1.01) and borders the cofactor-free Cys cluster, but Arg75 (RSA≈0.565; +1.13, −1.65) and Glu74 (RSA≈0.581; +1.04, −0.96) are exposed. This is not a generic burial story.
- **RNase A (6):** Ala4, Arg10, His12, Ser32, Ser50, Ala52. Mixed: Ser32 is the strongest ENS-only residue (z +2.90, SLAE −0.25; RSA≈0.41), Ala52 is exposed (RSA≈0.57), His12 is in the catalytic region.

ENS-only has the highest mean L0 half-set agreement (0.800 vs 0.712 other): on average these are **not** token-flip cases. **Physical hypothesis A (still Tier 0):** ENS-selective highs may reflect backbone-ensemble geometry, higher-order packing strain or correlated displacements that do not appear as angular dispersion of all-atom environments; alternatively they may include representation-specific sensitivity at rigid positions. The earlier stronger "buried core vs surface" reading is weakened by the corrected membership.

### SLAE-high / ENS-low: chemical-environment change with a stable backbone latent

Corrected SLAE-only membership is enriched for polar/charged side chains, with some non-polar exceptions:

- **DHFR (7):** Ile2, Gly15, Lys106, Glu118, Asp127, Glu129, Glu157. Examples with high exposure: Lys106 RSA≈0.51, Glu118≈0.65, Asp127≈0.65, Glu129≈0.50; Ile2 and Gly15 are the exceptions.
- **RNase A (6):** Arg39, Gln60, Thr78, Asn94, Asn103, Asp121. Arg39 is highly exposed (RSA≈0.65; raw sidechain RMSF≈3.90 Å), Asn94 is exposed (RSA≈0.58; sidechain RMSF≈2.62 Å), Gln60 sits in a loop (RSA≈0.26; ≈1.44 Å); Thr78 is moderately exposed (RSA≈0.42) with modest sidechain mobility (≈1.02 Å).
- **`2pu9_A` (6):** Gln13, Thr18, Arg38, Pro49, Ala94, Glu103. Arg38 has raw sidechain RMSF≈2.27 Å; Thr18 is the low-mobility exception (≈0.63 Å).

These residues can have stable backbone latent geometry while SLAE's all-atom environment reorganizes. Group-mean corrected χ1 circular variance is not elevated (0.179), so simple χ1 amplitude does not explain this group. The corrected χ2/χ3 re-audit gives weak pooled descriptive support for wider, more evenly occupied longer-torsion distributions in SLAE-only (values and caveats above and `sidechain_torsion_audit.md`), but the effect is uncertain, partly shared with both-high, heterogeneous across proteins and largely tracks raw sidechain mobility/exposure; it is not independent confirmation. Matched-control and sequential covariate-adjusted analyses (section 8) show it is not established beyond conventional raw sidechain mobility/exposure/residue type. Rotamer state occupancy of longer torsions (χ2–χ4), hydrogen-bond/electrostatic neighborhood changes or exposure-driven chemical plasticity remain plausible; the earlier elevated-χ1-width claim is withdrawn. **Physical hypothesis B (still Tier 0):** SLAE-selective highs carry backbone-silent chemical plasticity missed by a backbone-only encoder, or include side-chain/terminal/force-field noise with little backbone consequence. Raw sidechain displacement and longer-torsion width/occupancy give modest pooled support only, neither universal (section 6). It is not automatically "functionally important side chains".

## 3. Both-high is the consensus core but is heterogeneous

Corrected both-high mean Cα RMSF is 0.953 Å (other 0.928), mean RSA 0.363 (other 0.298, SLAE-only 0.381), mean L0 half-set agreement 0.665 (other 0.712; SLAE-only even lower at 0.589), and mean raw sidechain RMSF 1.605 Å (comparable to SLAE-only 1.643). Corrected membership:

- **DHFR (5):** Asn23, Gly121, Asp122, Ala143, Arg158 — FG/C-terminal loop/contact and Met20-end neighbourhoods.
- **RNase A (7):** Asp14, Ser15, Ser16, Asn24, Gln28, His48, Gln101 — N-terminal/loop polar hotspots.
- **`2pu9_A` (8):** Lys2, Thr3, Leu4, Ala5, Glu77, Cys78, His79, Cys80 — includes the cofactor-free active-site cluster, whose native functional interpretation is already downgraded.

Consensus-high therefore partly selects flexible, partly exposed regions seen by both models. It is a useful robustness core, but averaging erases model-exclusive signals by construction: buried ENS-only residues (DHFR Ile5/Ile94, `2pu9_A` Met72/Pro71), exposed ENS-only outliers (RNase Ser32, `2pu9_A` Arg75) and SLAE-only polar/charged residues (DHFR Lys106/Glu129/Asp127, RNase Arg39/Gln60, `2pu9_A` Arg38). DHFR Gly121 is in both-high yet is strongly SLAE-dominant in most time windows (section 7): the static consensus score does not capture that temporal asymmetry.

## 4. What disagreement could mean—and what would falsify each explanation

| Explanation | Prediction for testing |
|---|---|
| **Complementary modality signal** | ENS-only highs should show raw backbone geometric/torsional collective changes not captured by χ1 amplitude; SLAE-only highs should show side-chain rotamer state changes/χ2–χ4 width or occupancy differences (corrected χ2/χ3 re-audit gives weak pooled descriptive support only), H-bond rewiring or chemical-neighbor identity changes. Higher-order geometric readouts should predict the selective residuals out-of-sample. |
| **Representation-specific artifact/sensitivity** | ENS-only high at rigid buried residues may arise from small Cartesian/latent sensitivity or tokenizer encodings not tied to meaningful raw motion; SLAE-only high on exposed charged side chains may track all-atom environment rotations/noise. Test shuffled/undertrained encoders, alternative checkpoints and raw heavy-atom displacement without latent projection. |
| **Token/quantization boundary effect** | ENS-selective high should concentrate in rare-token/low-agreement residues. Corrected ENS-only has the **highest** mean L0 half-set agreement (0.800), so this is not what the ENS-only group shows on average. SLAE-only (0.589) and both-high (0.665) have lower agreement than other (0.712); token controls remain relevant especially for RNase/2pu9 consensus/SLAE-side signals, but do not explain most ENS-only examples. |
| **Force-field/cofactor-state consequence** | `2pu9_A` ENS-only residues Met72/Pro71 are buried near the missing Fe–S cluster and may reflect backbone rearrangement in the apo state; but Arg75/Glu74 are exposed, so a single cluster-relaxation story is not established. Holo/oxidized simulations and raw cluster geometry can test it. |

## 5. Consequences for research strategy

1. **Do not force a single consensus score as the only downstream readout.** Report three tracks: both-high consensus, ENS-selective, SLAE-selective. They may have different physical meaning and different applications.
2. **ENS-selective** residues are candidates for questioning backbone geometry/packing strain and representation sensitivity; start with buried hydrophobic examples (DHFR Ile5/Val78/Ile94; `2pu9_A` Met72/Pro71) and independent raw collective-coordinate measures, while keeping exposed outliers (RNase Ser32/Ala52; `2pu9_A` Arg75/Glu74) as discriminators.
3. **SLAE-selective** residues are candidates for side-chain/chemical-neighborhood plasticity missed by backbone-only latent; start with exposed charged/polar examples (DHFR Lys106/Glu118/Asp127/Glu129; RNase Arg39/Asn94/Asp121; `2pu9_A` Arg38/Gln13/Glu103) and corrected rotamer-state/occupancy, hydrogen-bond and χ2–χ4 analyses.
4. **Disagreement can be information rather than failure.** Treat it as complementary signal vs model-specific artifact hypotheses to discriminate; do not call one model "better" from this analysis alone.
5. **Validate externally and with controls.** All current groups are in-sample discovery on three enzymes, selected with descriptive z thresholds; no statistical enrichment, matched control, functional label or independent protein confirmation yet. This off-trail direction is Tier 0 exploratory.

## 6. Direct raw sidechain-mobility test gives pooled, weakened support—not a universal signature

From original ATLAS full trajectories (all heavy atoms, no encoder), per-residue sidechain heavy-atom RMSF about each atom's trajectory mean was averaged over R1–R3. This is a raw mobility measurement. File: `raw_sidechain_mobility.csv`; merged corrected table: `cross_model_disagreement_with_sidechain_mobility.csv` (groups from corrected residuals).

| Group | n with sidechain | Mean Cα RMSF Å | Mean sidechain-heavy RMSF Å | Mean (sidechain−Cα) RMSF Å |
|---|---:|---:|---:|---:|
| Both-high | 19 | 0.918 | 1.605 | 0.687 |
| ENS-only | 18 | 0.825 | **1.284** | **0.458** |
| SLAE-only | 18 | 0.871 | **1.643** | **0.772** |
| Other | 322 | 0.924 | 1.402 | 0.478 |

Pooled, ENS-only residues have the lowest raw sidechain mobility, while SLAE-only residues have the highest despite low/ordinary Cα RMSF. Examples: SLAE-only DHFR Glu129≈2.29 Å, Glu118≈1.76, Asp127≈1.75, Lys106≈1.43; RNase Arg39≈3.90, Asn94≈2.62, Asp121≈1.87; `2pu9_A` Arg38≈2.27, Gln13≈1.60. ENS-only DHFR Ile5/Ile94≈0.65 Å, Val78≈1.07; `2pu9_A` Met72≈0.84, Pro71≈0.69—but `2pu9_A` ENS-only Arg75≈2.09 and Glu74≈1.89 are clear exceptions, and SLAE-only Thr18≈0.63 is a low-mobility exception.

Across 377 residues with sidechains, raw sidechain-heavy RMSF correlates only **+0.017** with ENSEMBITS residual-z but **+0.172** with SLAE residual-z (Spearman). Per protein, sidechain RMSF vs residual-z: DHFR ENS +0.037, SLAE +0.197; RNase ENS +0.016, SLAE +0.226; `2pu9_A` ENS −0.076, SLAE +0.085. Group mean sidechain RMSF by protein (ENS-only / SLAE-only / other): DHFR 1.157 / 1.550 / 1.289; RNase 1.388 / 2.037 / 1.590; `2pu9_A` 1.379 / 1.342 / 1.351. Thus the pooled direction is driven mainly by DHFR and RNase; `2pu9_A` reverses slightly for the SLAE-only vs ENS-only comparison (summary values include all residues in each group; the table above uses residues with sidechains).

**Updated physical reading:** ENS-selective residues are not simply generic local flexibility hidden from SLAE; their pooled raw sidechains are relatively quiet, supporting a backbone/packing-geometry origin or ENS-specific sensitivity, but exposed high-mobility exceptions exist. SLAE-selective residues are not an artefact of angle normalization alone: pooled they show elevated raw sidechain displacement while backbone/Cα and ENSEMBITS latent are ordinary. The effect is modest (ρ≈0.17 pooled), not universal across proteins/residues, and does not establish function or model superiority. Raw sidechain RMSF is conventional and does not replace external validation.

## 7. Time-resolved disagreement: persistent dominance and handoff between representations

Using the corrected joint SLAE×ENSEMBITS window tables (17 overlapping 20 ns windows per protein), define `D_t(w,r)=ENS_resid_z(w,r)−SLAE_resid_z(w,r)`. Positive = ENS-dominant in that window; negative = SLAE-dominant. Files: `cross_model_temporal_disagreement_per_residue.csv`, `cross_model_temporal_disagreement_summary.json`.

| Protein | Protein×window observations | Mean absolute D_t | Fraction ENS-dominant | Fraction |D_t|>1 | Persistent ENS-dominant (≥12/17 windows) | Persistent SLAE-dominant | Intermittent both (≥4 windows each) |
|---|---:|---:|---:|---:|---:|---:|---:|
| DHFR | 2,703 | 0.979 | 48.7% | 40.3% | 53 residues | 60 | 72 |
| RNase A | 2,108 | 0.954 | 51.2% | 41.3% | 52 | 48 | 47 |
| `2pu9_A` | 1,870 | 0.945 | 50.6% | 40.1% | 44 | 46 | 41 |

Disagreement is not confined to a few odd outliers: roughly 40% of window×residue observations differ by more than one residual-SD, and about 8–10% by more than two (DHFR 10.1%, RNase 8.0%, `2pu9_A` 8.8%). Both model-dominant persistent classes are numerous, and a substantial intermittent class switches dominance during the 100 ns observation period.

**Persistent examples (corrected).** DHFR ENS-dominant includes Ile5 (17/17 windows ENS-dominant; meanD=+1.74), Ile94 (17/17; +1.33), Asp79 (14/17; +2.06), Ala145 (14/17; +2.00). Persistent SLAE-dominant includes Asp127 (17/17; meanD=−2.33), Arg52 (17/17; −1.61), Lys106 (17/17; −2.06), Glu129 (16/17; −2.34). RNase persistent ENS-dominant includes Ser32 (17/17; +2.63), Val118 (17/17; +2.39), Val108 (17/17; +2.26), Pro93 (+1.62); persistent SLAE-dominant includes Thr78 (17/17; −2.12), Gln60 (16/17; −1.79), Asn103 (17/17; −1.77), Asp83 (−1.71). `2pu9_A` persistent ENS-dominant is striking around the cofactor-free cluster: Arg75 (17/17; +2.50), Glu77 (+2.42), Met72 (+2.39), Met81 (+2.01), Cys50 (16/17; +1.83); persistent SLAE-dominant includes Gln13 (17/17; −1.81), Thr18 (17/17; −1.92), Lys56 (17/17; −1.73), Ser45 (−1.58). These mirror the full-trajectory split: buried/backbone-special ENS dominance versus mostly exposed polar/charged SLAE dominance, with the exceptions noted in section 2.

**Temporal handoff examples in DHFR (corrected).** Gly121 is SLAE-dominant in 14/17 windows (meanD=−1.41), with very large negative D_t early (window1 −2.40 through window6 −4.24), fading around windows9–11 and briefly reversing positive at windows12–14 (up to +2.33), then negative again late. Thr123 is also SLAE-dominant in 14/17 windows (meanD=−1.33), strongly negative early through window8 (to −2.98) and fading mid/late. Gly121 is not the ENSEMBITS peak residue itself, so this is a handoff/complementarity hypothesis, not proof that the same coordinate drives both waves.

Clearer within-residue switches occur at DHFR Glu120: SLAE-dominant early (window1 −2.71 through window8 −0.36), then switches to ENS-dominant from window9 onward (+1.08 rising to +2.60 at window13), with meanD +0.15 and 9 ENS-dominant / 8 SLAE-dominant windows. Asn37 is strongly ENS-dominant in the first four windows (+4.23,+3.83,+4.59,+2.70), fades and becomes mildly SLAE-dominant late (meanD +1.13, 11/17 ENS-dominant); Asn23 is ENS-dominant early/mid then strongly SLAE-dominant late (window13 −2.80; meanD −0.60); Leu24 is ENS-dominant mid-trajectory (+2.10 to +2.38 across windows5–11) then reverses late (meanD +0.99); His124 moves from SLAE-dominant early (−2.46 at window1) to mildly ENS-dominant late (window16 +1.62; meanD −0.88). Thus at least some residues show time-dependent representational handoff rather than a fixed per-residue property. These are discovery-set, three-replica, overlapping-window descriptions; statistical significance and reproducibility are not established.

**Sensitivity to overlapping windows.** Restricting to the five mutually non-overlapping 20 ns windows W1/W5/W9/W13/W17 leaves the qualitative picture intact: mean|D_t| DHFR 0.991, RNase 0.943, `2pu9_A` 0.927; ENS-dominant fractions 0.482/0.513/0.502; fraction |D_t|>1 0.409/0.400/0.375, close to full-17-window values. DHFR Gly121 sequence −2.40,−3.41,−1.18,+2.33,−0.49 (early SLAE dominance and mid reversal persist); Glu120 −2.71,−2.11,+1.08,+2.60,+1.11 (early SLAE→later ENS persists); Asn37 +4.23,+1.25,+1.56,−1.14,−0.91; His124 −2.46,−1.98,−0.26,+0.20,+0.84. Details: `temporal_disagreement_nonoverlap_check.md`. This removes overlap-induced pseudo-replication among reported time points but still uses the same three discovery trajectories; it is not independent validation. An exploratory overlapping-window lag cross-correlation is stored separately in `dhfr_temporal_leadlag_exploratory.json`; for DHFR Met20-end and C-term regions the descriptive lead was ENS→SLAE (negative lags stronger), FG had no clear lead, and per-residue post-hoc candidates are selection-biased. It does not establish microenvironmental priming or a universal temporal order.

**Physical/computational interpretations to test:** (a) backbone geometric rearrangement can precede/follow side-chain chemical-environment reorganization around FG/Met20/C-terminal loop communication; (b) SLAE's all-atom embedding can respond to early side-chain relaxation not yet reflected in backbone latent; (c) some switches, especially near termini/cofactor-free `2pu9_A`, may be force-field/state artifacts or window estimation noise. Independent trajectories and raw sidechain/backbone state trajectories are needed to distinguish them.

## 8. Matched-control / permutation / covariate-adjusted reanalysis (added 2027-01-01, goal round 2)

Script `05-analysis/scripts/matched_control_reanalysis.py`; full estimates in `matched_control_reanalysis.json`/`.md`; corrected canonical table only; Tier 0 in-sample exploratory, no multiple-testing correction.

**Raw signatures vs `other` do not show robust group-specific differences.** Unadjusted pooled differences are modest and within-protein permutation p values all >0.15: ENS-only vs other raw sidechain-heavy RMSF −0.118 Å (p=.533), RSA +0.056 (p=.350), CA RMSF −0.103 (p=.443); SLAE-only sidechain RMSF +0.242 Å (p=.211), RSA +0.082 (p=.160), CA RMSF −0.044 (p=.754). OLS with HC3 covariance adjusted for protein fixed effects, residue-type fixed effects and the two other conventional raw covariates: ENS-only sidechain RMSF −0.068 Å [95% CI −0.161,+0.026] p=.156, RSA +0.065 [−0.016,+0.147] p=.117, CA RMSF +0.019 [−0.049,+0.087] p=.580. SLAE-only sidechain RMSF +0.122 Å [−0.026,+0.270] p=.105, RSA +0.001 [−0.074,+0.075] p=.988; CA RMSF −0.124 [−0.234,−0.014] p=.028 conditionally negative while unadjusted null (post-hoc/suppressor-like). Nearest-neighbour matched controls (same protein and exact residue type, matched on the other conventional covariates): ENS-only sidechain RMSF +0.028 [−0.093,+0.160] (no quiet-sidechain signature); SLAE-only +0.311 [+0.068,+0.602] vs all same-type/same-protein controls +0.204 [−0.074,+0.557]—point estimate positive and larger under nearest matching but estimator-dependent. RSA matched differences are null for both groups. **Composition:** SLAE-only is nominally enriched for charged residues D/E/K/R, 9/19=47.4% vs other 77/336=22.9% (Fisher OR 3.03 p=.0249; within-protein permutation p=.0262, uncorrected small n); ENS-only 5/18=27.8% not enriched (p=.58); both-high 5/20=25% not enriched. All six terminal residues are in `other`; all 37 ENS-only/SLAE-only residues are non-terminal, so termini are not a confounder but also do not explain selectivity.

**Corrected χ2/χ3 torsion differences are largely explained by conventional covariates.** Sequential OLS coefficients for SLAE-only vs `other` (HC3 CI; M0 protein only, M1 +residue type, M2 +RSA+CA RMSF, M3 +raw sidechain-heavy RMSF, M4 +χ1 circular variance):
- χ2 amplitude: M0 +0.120 [−0.028,+0.268]; M1 +0.102 [+0.004,+0.200]; M2 +0.092 [+0.009,+0.176]; M3 +0.043 [−0.035,+0.121], p=.280; M4 +0.051 [−0.030,+0.132].
- χ2 occupancy entropy: M0 +0.122 [−0.039,+0.283]; M1 +0.094 [−0.022,+0.210]; M2 +0.086 [−0.020,+0.192]; M3 +0.033 [−0.060,+0.126], p=.483; M4 +0.043 [−0.054,+0.139].
- χ3 amplitude: M0 +0.132 [−0.073,+0.336]; M1 +0.030 [−0.164,+0.223]; M2 +0.024 [−0.168,+0.215]; M3 −0.021 [−0.183,+0.141]; M4 +0.008 [−0.154,+0.170].
- χ3 entropy: M0 +0.109 [−0.009,+0.226]; M1 +0.051 [−0.081,+0.183]; M2 +0.042 [−0.091,+0.175]; M3 −0.014 [−0.102,+0.075]; M4 +0.017 [−0.070,+0.104].
- χ1 amplitude/entropy show no positive selective effect; χ1 amplitude SLAE-only is if anything lower after conditioning on raw sidechain RMSF (M3 −0.076 [−0.135,−0.017], p=.012), not elevated.

Nearest-neighbour matched controls (same protein and exact residue type; primary matching on raw sidechain RMSF+RSA+CA RMSF+χ1; tight sensitivity on sidechain RMSF only) reproduce higher SLAE-only χ2 amplitude/entropy: primary +0.162 [+0.051,+0.278] / +0.169 [+0.053,+0.292]; tight +0.160 [+0.047,+0.277] / +0.167 [+0.014,+0.324]. However even tight matches leave targets about 0.23 Å more mobile than controls (1.793 vs 1.561 Å; absolute SMD ≈0.29), so matched differences cannot be read as "beyond conventional mobility". χ3 matched differences all have CIs including zero. ENS-only matched differences are not positive: χ2 amplitude −0.029 [−0.221,+0.128], entropy −0.043 [−0.246,+0.148]; χ3 estimates negative with tiny n=4 (entropy primary −0.150 [−0.270,−0.048], exploratory only).

**Verdict:** ENS-only raw quiet-sidechain signature is not robust; SLAE-only charged enrichment is a nominal composition clue; the weak pooled SLAE-only χ2/χ3 longer-torsion width/occupancy difference is not established beyond residue type/protein/exposure/backbone mobility/χ1 and is attributed mostly to conventional raw sidechain mobility in adjusted models. The positive matched χ2 amplitude/entropy estimate leaves at most a candidate for prospective matched or perturbation tests, not a mechanism or a confirmed group phenotype. Tier 0 only.

## 9. Systematic raw backbone H-bond / side-chain polar-contact / packing-contact profiles (added 2027-01-01, goal round 3)

Scripts `05-analysis/scripts/audit_hbond_contact_profiles.py` -> `hbond_contact_group_profiles.csv`/`.provenance.json`; `summarize_hbond_contact_profiles.py` -> `hbond_contact_group_summary.md`/`.json`. Raw ATLAS P100 frames R1–R3, three proteins, corrected groups. **Heavy-atom distance-only geometric proxies; no hydrogens/angles/protonation/direction**; may include non-H-bond polar proximity. Tier 0 exploratory, in-sample; many metrics, no multiplicity correction. Positive QC: DHFR backbone pair occupancies reproduce earlier all-frame proxies: Ile14 N→Thr123 O 0.963 vs 0.968; Arg158 N→Gln108 O 0.950 vs 0.941; Gly121 N→Val119 O 0.370 vs 0.392.

**Backbone N(non-PRO)–O proxy ≤3.5 Å, |i−j|≥2, per-residue total degree (donor+acceptor).** Group means: ENS-only 1.994 (n=18), SLAE-only 1.425 (19), both-high 1.242 (20), other 1.729 (336). Unadjusted vs other: ENS-only +0.265 [−0.086,+0.624], within-protein permutation p=.335; SLAE-only −0.304 [−0.839,+0.280], p=.261; both-high −0.486 [−0.981,+0.043], p=.079. Covariate-adjusted OLS (protein+residue-type FE, RSA, Cα RMSF, raw sidechain-heavy RMSF; n=377): ENS-only **+0.429 [+0.024,+0.834], p=.038**; SLAE-only −0.304 [−0.815,+0.208], p=.245; both-high −0.434 [−0.917,+0.049], p=.078. Sensitivity without sidechain-mobility covariate, all n=393: ENS-only +0.428 [+0.025,+0.830], p=.037. Matched controls (same protein, exact residue type, nearest on RSA+Cα RMSF): ENS-only +0.877 [+0.327,+1.394], 13/18 pairs positive, per-protein mean diff DHFR +0.580, RNase +1.693, 2pu9 +0.249; SLAE-only −0.157 [−0.752,+0.506]; both-high −0.555 [−1.174,+0.024]. All same-protein same-type `other` controls for ENS-only: +0.508 [+0.042,+0.949]. Both-high lower backbone donor occupancy adjusted −0.223 [−0.384,−0.062] p=.007 and raw donor-degree lower. **This is a new exploratory ENS-only lead:** ENS-only residues appear unusually embedded in backbone N–O coordination for their residue type/exposure/backbone flexibility; one of many metrics, n=18, raw permutation not significant, controls do not capture secondary structure. Not mechanism or confirmed H-bond network; both representation residuals correlate only weakly with this proxy (bb degree vs ENS/SLAE resid ρ −0.029/−0.052).

**Side-chain polar-contact proxy (side-chain N/O within 3.5 Å of any N/O of another residue; n=212 polar-capable).** Partner-count means ENS-only 0.825 (n=9), SLAE-only 0.648 (15), both-high 1.030 (14), other 0.838 (174). Adjusted SLAE-only −0.054 [−0.341,+0.232] p=.711; ENS-only −0.004 [−0.236,+0.228]; both-high +0.264 [−0.108,+0.636]. Matched SLAE-only −0.349 [−0.719,+0.042]; persistent partners ≥50% frames adjusted SLAE-only −0.165 [−0.434,+0.104], matched −0.533 [−1.089,−0.022] but matched controls remain less mobile (SMD≈0.37). **No positive support for an enhanced side-chain H-bond/polar network in SLAE-only; direction if anything lower.** Proxy ignores direction/angles/protonation so cannot rule out directional rewiring.

**Side-chain heavy-atom packing contacts (closest side-chain heavy distance ≤4.5 Å, |i−j|≥3; n=377 non-Gly).** Partner-count means ENS-only 2.291, SLAE-only 1.857, both-high 1.981, other 2.784; persistent ≥50% frames means 2.315/1.741/1.912/2.870. Raw SLAE-only deficits: partner count diff −0.926 [−1.480,−0.305], permutation p=.043; persistent −1.129 [−1.769,−0.399], p=.026; both-high also lower raw. But covariate-adjusted OLS coefficients collapse: SLAE-only partner count +0.010 [−0.302,+0.323], persistent −0.087 [−0.522,+0.347]; both-high +0.078 [−0.276,+0.433]. Packing count tracks RSA (−0.877), Cα RMSF (−0.606), raw sidechain mobility (−0.635); raw deficit reflects exposed/flexible selective residues, not group-specific packing. Matched packing differences are not negative (ENS-only persistent +0.500 [+0.093,+0.926] vs matched controls).

**Verdict:** raw contact proxies give a new exploratory ENS-only backbone-coordination lead, no support for SLAE-only-specific H-bond/polar network or packing deficits beyond conventional structure/mobility. All Tier 0; raw proxies correlate weakly with model residuals and are not confirmatory.

## Reproducibility files

- Per-residue corrected table: `05-analysis/results/slae_panel/cross_model_disagreement_per_residue.csv`; corrected group summary: `cross_model_disagreement_summary.json`.
- Corrected temporal table/summary: `cross_model_temporal_disagreement_per_residue.csv`, `cross_model_temporal_disagreement_summary.json`; non-overlap sensitivity: `temporal_disagreement_nonoverlap_check.md`; exploratory DHFR lag: `dhfr_temporal_leadlag_exploratory.json`.
- Corrected χ1 covariates: `05-analysis/results/conventional_covariates/{3dau_A,7rsa_A,2pu9_A}_conventional_covariates.csv`.
- Raw mobility: `raw_sidechain_mobility.csv`, merged `cross_model_disagreement_with_sidechain_mobility.csv`.
- Transition/DSSP merges: `cross_model_disagreement_with_transition_rates.csv`, `cross_model_disagreement_with_dssp.csv`.
- Corrected torsion re-audit: `raw_sidechain_rotamer_chi123.csv` (overwritten with corrected per-replica χ1/χ2/χ3 circular variance, occupancy fractions, dominant occupancy, normalized entropy), `cross_model_disagreement_with_chi123.csv` (merged corrected columns), `raw_sidechain_rotamer_chi123.provenance.json`, `sidechain_torsion_audit.md`/`.json`, scripts `05-analysis/scripts/audit_sidechain_torsions.py` and `summarize_sidechain_torsions.py`. Positive control χ1 vs corrected `conventional_covariates`: max abs diff 4.77e-7.
- Matched-control/permutation/covariate-adjusted reanalysis: `matched_control_reanalysis.md`/`.json`, script `05-analysis/scripts/matched_control_reanalysis.py` (seed 20271101, B=20000, OLS HC3, nearest-neighbour matching with replacement). Tier 0 exploratory; results summarized in section 8.
- Systematic raw contact profiles: `hbond_contact_group_profiles.csv`, `hbond_contact_group_profiles.provenance.json`, `hbond_contact_group_profiles.audit.log`, `hbond_contact_group_summary.md`/`.json`/`.log`, scripts `05-analysis/scripts/audit_hbond_contact_profiles.py`, `summarize_hbond_contact_profiles.py`; summarized in section 9.
