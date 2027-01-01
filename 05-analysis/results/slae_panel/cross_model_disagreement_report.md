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

Corrected χ1 circular variance is highest in both-high (0.257) and is **not** elevated in SLAE-only (0.179) relative to ENS-only (0.169) or other (0.195). The corrected raw χ2/χ3 amplitude/occupancy re-audit (`audit_sidechain_torsions.py`; χ1 positive control matches corrected covariates to 4.77e-7) gives an exploratory pooled signal for longer torsions in SLAE-only: χ2 circular variance 0.440 (n=15) vs ENS-only 0.311 (n=13) / other 0.317 (n=207), with both-high also high at 0.444 (n=12); χ3 0.722 (n=9) vs ENS-only 0.470 (n=4) / other 0.585 (n=80), both-high 0.590 (n=5). Normalized rotamer occupancy entropy shows the same ordering: χ2 SLAE-only 0.610 vs ENS-only 0.464 / other 0.485 / both-high 0.637; χ3 0.859 vs 0.586 / 0.749 / 0.792. But bootstrap CIs for SLAE-only minus ENS-only and minus other include zero for χ2 and χ3 amplitude, both-high is equally wide/even for χ2, DHFR reverses for χ2 (ENS 0.432 > SLAE 0.382), RNase drives the pooled elevation, χ3 n is tiny, and the raw torsions correlate mainly with raw sidechain mobility/exposure and only weakly with model residuals. Details: `sidechain_torsion_audit.md`. The χ1 *transition-rate* results (raw rotamer transition table, independent of the covariate bug) found similar χ1 flip rates in ENS-only and SLAE-only and near-zero correlations with residuals.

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

These residues can have stable backbone latent geometry while SLAE's all-atom environment reorganizes. Group-mean corrected χ1 circular variance is not elevated (0.179), so simple χ1 amplitude does not explain this group. The corrected χ2/χ3 re-audit gives weak pooled descriptive support for wider, more evenly occupied longer-torsion distributions in SLAE-only (values and caveats above and `sidechain_torsion_audit.md`), but the effect is uncertain, partly shared with both-high, heterogeneous across proteins and largely tracks raw sidechain mobility/exposure; it is not independent confirmation. Rotamer state occupancy of longer torsions (χ2–χ4), hydrogen-bond/electrostatic neighborhood changes or exposure-driven chemical plasticity remain plausible; the earlier elevated-χ1-width claim is withdrawn. **Physical hypothesis B (still Tier 0):** SLAE-selective highs carry backbone-silent chemical plasticity missed by a backbone-only encoder, or include side-chain/terminal/force-field noise with little backbone consequence. Raw sidechain displacement and longer-torsion width/occupancy give modest pooled support only, neither universal (section 6). It is not automatically "functionally important side chains".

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

## Reproducibility files

- Per-residue corrected table: `05-analysis/results/slae_panel/cross_model_disagreement_per_residue.csv`; corrected group summary: `cross_model_disagreement_summary.json`.
- Corrected temporal table/summary: `cross_model_temporal_disagreement_per_residue.csv`, `cross_model_temporal_disagreement_summary.json`; non-overlap sensitivity: `temporal_disagreement_nonoverlap_check.md`; exploratory DHFR lag: `dhfr_temporal_leadlag_exploratory.json`.
- Corrected χ1 covariates: `05-analysis/results/conventional_covariates/{3dau_A,7rsa_A,2pu9_A}_conventional_covariates.csv`.
- Raw mobility: `raw_sidechain_mobility.csv`, merged `cross_model_disagreement_with_sidechain_mobility.csv`.
- Transition/DSSP merges: `cross_model_disagreement_with_transition_rates.csv`, `cross_model_disagreement_with_dssp.csv`.
- Corrected torsion re-audit: `raw_sidechain_rotamer_chi123.csv` (overwritten with corrected per-replica χ1/χ2/χ3 circular variance, occupancy fractions, dominant occupancy, normalized entropy), `cross_model_disagreement_with_chi123.csv` (merged corrected columns), `raw_sidechain_rotamer_chi123.provenance.json`, `sidechain_torsion_audit.md`/`.json`, scripts `05-analysis/scripts/audit_sidechain_torsions.py` and `summarize_sidechain_torsions.py`. Positive control χ1 vs corrected `conventional_covariates`: max abs diff 4.77e-7.
