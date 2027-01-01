# Where ENSEMBITS and SLAE disagree: an off-trail exploratory analysis

Date: 2027-01-01. CPU-only secondary analysis of already-computed full-P100 residuals in DHFR, RNase A and `2pu9_A`; independent DHFR CUDA MD was not involved. This is a new **Tier 0 exploratory** direction, not part of the Tier 1 confirmation package. Thresholds (z>1 etc.) are descriptive and chosen for interpretation, not validated cutoffs.

## Question

The Tier 1 result asked where two representations agree. Here we ask the complement: after each model is adjusted for its conventional covariates, where do their standardized residual rankings diverge, and is the disagreement structured?

For every residue define:

- `ENS_resid_z`: ENSEMBITS continuous-latent residual z after log window/full local Cα RMSF, χ1, has-χ1 and RSA;
- `SLAE_resid_z`: SLAE angular-plasticity residual z after the same covariates;
- signed discordance `D = ENS_resid_z − SLAE_resid_z` (positive = ENS-selective, negative = SLAE-selective);
- groups: both-high (`ENS>1 and SLAE>1`), ENS-only (`ENS>1 and SLAE<0`), SLAE-only (`SLAE>1 and ENS<0`), other.

## 1. Disagreement is large in rank space

| Protein | n | Raw `BW_z` vs raw SLAE angular z, ρ | Residual ρ | Residual ρ² (rank-shared %) |
|---|---:|---:|---:|---:|
| DHFR | 159 | +0.474 | +0.321 | ≈10.3% |
| RNase A | 124 | +0.435 | +0.394 | ≈15.5% |
| `2pu9_A` | 110 | +0.407 | +0.355 | ≈12.6% |

Most standardized residual rank variance is not shared. Across all 393 residues: 28 are both-high, **23 ENS-only**, **19 SLAE-only**, and 323 other. Top-decile membership overlap is also limited: DHFR only 1/16 (Jaccard 0.032), RNase 6/12 (0.333), `2pu9_A` 6/11 (0.375). Averaging the two models therefore changes the priority list; it is not a cosmetic denoising.

## 2. The two selective groups have different residue-environment signatures

Pooled group means (descriptive; the three proteins contribute different numbers):

| Group | n | Mean Cα RMSF Å | Mean χ1 circvar | Mean RSA | Mean raw φ+ψ CV sum | Mean L0 half-split modal frequency | Mean L0 token rarity | Mean raw SLAE angular dispersion |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Both-high | 28 | 1.108 | 0.653 | 0.415 | 0.921 | **0.618** | 5.441 | 0.048 |
| ENS-only | 23 | 0.880 | 0.636 | 0.330 | 0.941 | **0.804** | 5.096 | 0.015 |
| SLAE-only | 19 | 0.847 | 0.634 | **0.415** | 0.942 | 0.786 | 5.094 | 0.030 |
| Other | 323 | 0.914 | 0.645 | 0.291 | 0.942 | 0.825 | 5.033 | 0.019 |

Pooled signed `D` correlates almost zero with local Cα RMSF (−0.072), χ1 variance (+0.006), has-χ1 (+0.012), RSA (−0.085), raw φ+ψ variance (+0.001), L0 rarity (+0.057) or L0 modal frequency (−0.049). Thus the ENS-vs-SLAE disagreement is **not simply one model seeing flexibility, termini, exposure or token instability**. (Correlations with each model's own residual, or raw SLAE dispersion, are partly built into `D` and are not interpreted as discovery.)

### ENS-high / SLAE-low: backbone-visible, chemical-angle-silent heterogeneity

Typical residues in the ENS-only group are **hydrophobic/buried or backbone-special positions** with high L0 token agreement, not token-flip cases:

- **DHFR:** Ile5, His45, Val78, Asp79, Pro89, Ile91, Ile94, Val119, Asp131. The first cluster includes buried core residues (e.g. Ile5 RSA≈0.04, L0 modal frequency=1; Ile94 RSA≈0.08, modal=1). ENS sees high replica divergence while local SLAE angular plasticity is near/below average.
- **`2pu9_A`:** Pro71, Met72, Glu74, Arg75, Lys76, Leu82, bordering the cofactor-free Cys cluster. Met72 RSA≈0.015, ENS residual z≈+1.97, SLAE≈−0.96, L0 modal=1. This looks like backbone/cluster geometry changing without corresponding angular spread of the learned all-atom environments.
- **RNase A:** Ala4, His12, Ser32, Ser50, Ala52, Thr82, Thr87, Gly88. Here cases are mixed: Ser32 has low token modal frequency≈0.67 and is ENS-selective; Gly88 lacks a χ1 and may be a backbone-special case; His12 is catalytic-region.

**Physical hypothesis A:** ENS-selective high residues report local backbone-ensemble geometry or higher-order packing divergence that does not manifest as broad angular dispersion of all-atom chemical environments. Possible origins: backbone strain, correlated displacements around buried packing defects, or a representation-specific sensitivity. Many are not obviously exposed loops, so it is not a generic “surface flexibility missed by SLAE” story.

### SLAE-high / ENS-low: chemical-environment change with a stable backbone latent

This group is enriched for **solvent-exposed polar/charged side chains**, even though group-average χ1 circular variance is not elevated:

- **DHFR:** Arg33, Arg52, Lys58, Lys106, Lys109, Asp116, Glu118 (plus some others near threshold). Mean RSA in this selective set is higher than ENS-only.
- **RNase A:** Arg39, Gln55, Gln60, Glu86, Asn103, Asp121. Gln55/Gln60 lie in loop regions; Arg39/Asp121 have high exposure and charged side chains.
- **`2pu9_A`:** Gln13, Arg38, Ala94, Glu103, Lys106.

These residues can have stable backbone latent geometry while SLAE's all-atom environment rotates/rearranges chemically—e.g. side-chain rotamers, hydrogen-bond/electrostatic neighborhood changes, or exposure-driven chemical plasticity. Circular χ1 variance alone does not capture this (group mean similar to other residues), so rotamer *state occupancy*, longer side-chain torsions χ2–χ4, or neighborhood chemical identities are more plausible than simple local χ1 amplitude.

**Physical hypothesis B:** SLAE-selective high residues carry backbone-silent chemical plasticity: the backbone latent changes little, but the local full-atom angular environment is heterogeneous. This could be genuine complementary information missed by a backbone-only encoder, or could include side-chain/terminal/force-field noise that has little backbone consequence. It is not automatically “functionally important side chains”.

## 3. Both-high is the consensus but looks qualitatively different

Both-high mean L0 half-split modal frequency is lowest (0.618 vs 0.82 other), mean RMSF highest (1.108 Å), RSA elevated (0.415). It contains canonical flexible-loop regions and many known polar residues:

- DHFR: Met1, Asn23, Leu24, Leu28, Leu110, Asp122, Asp142, Ala143, Asp144, Arg158—Met20-end/FG/C-terminal loop neighborhoods;
- RNase A: Asp14, Ser15, Ser16, Thr17, Ser18, Asn24, Gln28, Ser89, Gln101—N-terminal/loop polar hotspots;
- `2pu9_A`: Lys2, Thr3, Ala5, Asn9, Glu77, Cys78, His79, Cys80, Ser108—includes the cofactor-free active-site cluster, whose native functional interpretation is already downgraded.

Consensus-high therefore partly selects **flexible, exposed, token-unstable regions seen by both models**. That is a useful robustness core, but averaging can erase model-exclusive strong signals such as DHFR Gly121 (very high SLAE residual, only modest ENS residual) or buried ENS-selective core residues.

## 4. What disagreement could mean—and what would falsify each explanation

| Explanation | Prediction for testing |
|---|---|
| **Complementary modality signal** | ENS-only highs should show raw backbone geometric/torsional collective changes not captured by χ1 amplitude; SLAE-only highs should show side-chain rotamer state changes/χ2–χ4 alternation, H-bond rewiring or chemical-neighbor identity changes. Higher-order geometric readouts should predict the selective residuals out-of-sample. |
| **Representation-specific artifact/sensitivity** | ENS-only high at rigid buried residues may arise from small Cartesian/latent sensitivity or tokenizer encodings not tied to meaningful raw motion; SLAE-only high on exposed charged side chains may track all-atom environment rotations/noise. Test shuffled/undertrained encoders, alternative checkpoints and raw heavy-atom displacement without latent projection. |
| **Token/quantization boundary effect** | ENS-selective high should concentrate in low-modal-frequency/rare-token residues. This is **not** what the ENS-only group shows on average (modal 0.804; many buried examples modal=1). Both-high is much more token-unstable. Token controls remain relevant especially for RNase/2pu9 consensus, but do not explain most ENS-only examples. |
| **Force-field/cofactor-state consequence** | `2pu9_A` ENS-only residues around Met72/Pro71/Arg75 may reflect backbone rearrangement near the missing Fe–S cluster; this would be an apo-state relaxation signature rather than native information. Holo/oxidized simulations and raw cluster geometry can test it. |

## 5. Consequences for research strategy

1. **Do not force a single consensus score as the only downstream readout.** Report three tracks: both-high consensus, ENS-selective, SLAE-selective. They may have different physical meaning and different applications.
2. **ENS-selective** residues are candidates for questioning backbone geometry/packing strain and representation sensitivity; start with buried hydrophobic examples (DHFR Ile5/Val78/Ile94; `2pu9_A` Met72/Arg75) and independent raw collective-coordinate measures.
3. **SLAE-selective** residues are candidates for side-chain/chemical-neighborhood plasticity missed by backbone-only latent; start with exposed charged examples (DHFR Arg52/Lys106; RNase Gln55/Gln60/Arg39; `2pu9_A` Arg38) and raw rotamer-state / hydrogen-bond / χ2–χ4 analyses.
4. **Disagreement can be information rather than failure.** Treat it as complementary signal vs model-specific artifact hypotheses to discriminate; do not call one model “better” from this analysis alone.
5. **Validate externally.** All current groups are in-sample discovery on three enzymes, selected with descriptive z thresholds; no statistical enrichment, functional label, or independent protein confirmation yet. This off-trail direction is Tier 0 exploratory.

## 6. Direct raw sidechain-mobility test supports the two selective physical signatures

Added after the first pass: from original ATLAS full trajectories (all heavy atoms, no encoder), we computed per-residue sidechain heavy-atom RMSF about each atom's trajectory mean, averaged over R1–R3. This is a raw mobility measurement, not model output. File: `raw_sidechain_mobility.csv`; merged table: `cross_model_disagreement_with_sidechain_mobility.csv`.

| Group | n with sidechain | Mean Cα RMSF Å | Mean sidechain-heavy RMSF Å | Mean (sidechain−Cα) RMSF Å |
|---|---:|---:|---:|---:|
| Both-high | 28 | 1.108 | 1.857 | 0.749 |
| ENS-only | 22 | 0.880 | **1.222** | **0.389** |
| SLAE-only | 19 | 0.847 | **1.813** | **0.965** |
| Other | 308 | 0.914 | 1.368 | 0.458 |

ENS-only residues have lower sidechain mobility than ordinary residues despite high ENSEMBITS latent residual; SLAE-only residues have sidechain mobility comparable to both-high loops while their Cα RMSF remains low/ordinary and ENSEMBITS latent residual is low. SLAE-only includes e.g. DHFR Arg33 sidechain RMSF≈2.54 Å, Arg52≈3.08 Å, RNase Arg39≈3.90 Å, Gln55≈1.68 Å; ENS-only includes DHFR Ile5/Ile91/Ile94≈0.65 Å, Ala52≈1.09 Å, etc.

Across 377 residues with sidechains, raw sidechain-heavy RMSF correlates only +0.059 with ENSEMBITS residual-z but **+0.257 with SLAE residual-z**; sidechain-minus-Cα RMSF correlates +0.094 with ENS residual-z and **+0.329 with SLAE residual-z**, and −0.187 with signed ENS−SLAE discordance. Within each protein, SLAE residual-z still correlates positively with raw sidechain RMSF after partialling rank Cα RMSF and χ1 circular variance (Spearman rank-residual ρ: DHFR +0.438, RNase +0.391, `2pu9_A` +0.219; n=100/100/96 non-glycine/proline-with-χ1 entries).

**Updated physical reading:** the ENS-selective group is not simply generic local flexibility hidden from SLAE; its raw sidechains are relatively quiet, supporting a backbone/packing-geometry origin (or ENS-specific sensitivity). The SLAE-selective group is not an artefact of angle normalization alone: those residues have elevated raw sidechain displacement while their backbone/Cα and ENSEMBITS latent are quiet. This is direct original-coordinate support that the two representations can disagree in a physically meaningful, modality-specific way. It still does not establish function or superiority; exposed sidechain motion can be functionally inert, and ENS-only geometry could include model-specific sensitivity. Raw sidechain RMSF is itself conventional and does not replace external validation.

## 7. Time-resolved disagreement: persistent dominance and handoff between representations

Using the existing joint SLAE×ENSEMBITS window tables (17 overlapping 20 ns windows per protein), define `D_t(w,r)=ENS_resid_z(w,r)−SLAE_resid_z(w,r)`. Positive = ENS-dominant in that window; negative = SLAE-dominant. Files: `cross_model_temporal_disagreement_per_residue.csv`, `cross_model_temporal_disagreement_summary.json`.

| Protein | Protein×window observations | Mean absolute D_t | Fraction ENS-dominant | Fraction |D_t|>1 | Persistent ENS-dominant (≥12/17 windows) | Persistent SLAE-dominant | Intermittent both (≥4 windows each) |
|---|---:|---:|---:|---:|---:|---:|---:|
| DHFR | 2,703 | 0.961 | 48.7% | 39.7% | 55 residues | 54 | 76 |
| RNase A | 2,108 | 0.946 | 49.1% | 39.9% | 49 | 50 | 42 |
| `2pu9_A` | 1,870 | 0.926 | 50.5% | 39.3% | 44 | 43 | 39 |

Disagreement is not confined to a few odd outliers: roughly 40% of window×residue observations differ by more than one residual-SD, and ~8–10% by more than two. Both model-dominant persistent classes are numerous, and a substantial intermittent class switches dominance during the 100 ns observation period.

**Persistent examples.** DHFR ENS-dominant includes Ile5 (all17 windows ENS-dominant; meanD=+1.64), Ile94 (17/17; +1.33), Asp79 (14/17;+1.90), Ala145(+2.07). Persistent SLAE-dominant includes Asp127 (17/17; meanD=−2.22), Arg52 (17/17;−1.93), Lys106 (17/17;−1.84), Glu129 (−2.05). RNase persistent ENS-dominant includes Ser32 (17/17;+2.51), Val118 (17/17;+2.46), Pro114(+2.08), Gly88(+1.64); persistent SLAE-dominant includes Ser77(17/17;−2.15), Thr78(17/17;−1.89), Gln55(17/17;−1.88), Glu86(−1.65). `2pu9_A` persistent ENS-dominant is striking around the cofactor-free cluster: Arg75(17/17;+2.33), Glu77(+2.29), Met72(+2.26), Met81(+2.10), plus Cys50(+1.99); persistent SLAE-dominant includes Gln13(17/17;−1.84), Lys56(−1.81), Ser45(−1.72), Arg38(−1.55). These mirror the full-trajectory physical split: buried/backbone-special ENS dominance versus exposed polar/charged SLAE dominance.

**Temporal handoff examples in DHFR.** Gly121 is SLAE-dominant in14/17 windows (meanD=−1.30), with very large negative D_t early (window1 −2.40 through window6 −4.24), fading around windows10–12 and briefly reversing positive only at windows12–14. Thr123 follows a similar early SLAE-dominant pattern (14/17). This complements the earlier observation that SLAE FG Gly121 plasticity is strong early while ENSEMBITS FG-core wave peaks later; Gly121 is not the ENSEMBITS peak residue itself, so this is a handoff/complementarity hypothesis, not proof that the same coordinate drives both waves.

Clearer within-residue switches occur at DHFR Glu120: SLAE-dominant early (D_t≈−2.09 to−0.83 through mid), then switches to ENS-dominant from window9 onward (positive up to+2.48), with meanD+0.28 and9/8 split. Asn37 is strongly ENS-dominant in the first four windows (+4.54,+4.03,+4.57,+2.66), then fades and becomes mildly SLAE-dominant late; Asn23 is ENS-dominant early/mid then strongly SLAE-dominant late (window12 −2.61 etc); Leu24 is ENS-dominant mid-trajectory then reverses late; His124 moves from SLAE-dominant early to ENS-dominant late. Thus at least some residues show time-dependent representational handoff rather than a fixed per-residue property. These are discovery-set, three-replica, overlapping-window descriptions; statistical significance and reproducibility are not established.

**Physical/computational interpretations to test:** (a) backbone geometric rearrangement can precede/follow side-chain chemical-environment reorganization around FG/Met20/C-terminal loop communication; (b) SLAE's all-atom embedding can respond to early side-chain rotamer relaxation not yet reflected in backbone latent; (c) some switches, especially near termini/cofactor-free `2pu9_A`, may be force-field/state artifacts or window estimation noise. Independent trajectories and raw sidechain/backbone state trajectories are needed to distinguish them.

## Reproducibility files

- Per-residue table: `05-analysis/results/slae_panel/cross_model_disagreement_per_residue.csv`
- Summary/top selective residues/correlations: `05-analysis/results/slae_panel/cross_model_disagreement_summary.json`
- Upstream merged tables and CPU raw-dihedral audit remain unchanged.
