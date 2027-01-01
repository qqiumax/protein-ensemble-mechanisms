# Research directions: cross-representation AGREEMENT and DISAGREEMENT

Date: 2027-01-01. Both directions are now tracked as first-class research lines. Agreement produced the current Tier 1 measurement-level candidate; disagreement is a newly opened Tier 0 exploratory line with direct raw-coordinate support. Neither direction implies biological function or mechanism yet.

## Direction A — AGREEMENT: what do ENSEMBITS and SLAE share?

**Current status: Tier 1 candidate signal (measurement level).**

- After conventional-covariate adjustment, ENSEMBITS continuous-latent residual-z and SLAE angular-plasticity residual-z correlate positively in three non-homologous enzymes: DHFR +0.321, RNase A +0.394, `2pu9_A` +0.355 (full-trajectory Spearman; bootstrap CIs exclude zero).
- All 17×3=51 protein×window residual correlations are positive; window-overall ρ +0.231/+0.291/+0.250.
- Controlling nine same-encoder token rarity/instability metrics leaves partial ρ +0.339 (DHFR), +0.234 (RNase), +0.213 (`2pu9_A`), all CIs above zero but attenuated in two proteins.
- Agreement is concentrated in flexible/exposed/token-unstable consensus regions such as DHFR Met20/FG/C-terminal loops and RNase polar loop hotspots; both-high mean Cα RMSF1.108 Å, RSA0.415, L0 half-split modal frequency0.618.

### Questions for the Agreement line

1. What physical motion produces the shared residual beyond RMSF/χ1/RSA? Candidate: coupled backbone–sidechain collective motions, loop/interface packing changes, or solvent-exposure chemical dynamics.
2. Is the shared residual predictive of external function (allosteric/regulatory sites, cryptic pockets, perturbation sensitivity) beyond flexibility and single-model scores?
3. Does agreement generalize to genuinely held-out proteins, independent force fields, experimental ensembles and checkpoints without target-fold familiarity?
4. Can the consensus score be used practically as simulation QC (detect relaxation/missing-cofactor artifacts) or as a robust triage score for dynamics/perturbation experiments?
5. When does averaging help? Consensus suppresses model-specific strong signals (e.g. DHFR Gly121 is high in SLAE but only modest in ENS), so consensus vs component scores must be compared downstream.

**Near-term Agreement actions:** finish independent DHFR trajectory validation for temporal agreement; freeze consensus formula; benchmark consensus score against external allosteric labels and matched baselines; test on held-out panel proteins.

## Direction B — DISAGREEMENT: what does each representation see that the other misses?

**Current status: Tier 0 exploratory, newly opened.**

Definitions: `ENS_resid_z`, `SLAE_resid_z` after same conventional adjustment; signed `D=ENS−SLAE`. Descriptive groups: both-high (both>1), ENS-only (ENS>1,SLAE<0), SLAE-only (SLAE>1,ENS<0). These cutoffs are not validated.

### B1. ENS-selective high / SLAE low: backbone/packing geometry with quiet sidechains?

- Count across three proteins: **23** residues; examples DHFR Ile5/Val78/Asp79/Pro89/Ile91/Ile94/Val119/Asp131, `2pu9_A` Pro71/Met72/Glu74/Arg75/Lys76/Leu82, RNase Ala4/His12/Ser32/Ser50/Ala52/Thr82/Thr87/Gly88.
- Often buried/hydrophobic or backbone-special; L0 token modal frequency mean0.804 (not low); many examples have perfect half-split token agreement, so not a token-flip artefact.
- Raw ENSEMBITS `BW_z` percentile≈87.9, raw SLAE angular percentile≈38.6. Mean raw Cα RMSF0.880 Å, sidechain-heavy RMSF**1.222 Å** (lower than other residues1.368 Å); sidechain-minus-Cα0.389 Å.
- Physical hypothesis: backbone/local packing or collective displacement visible to an ensemble backbone encoder but not accompanied by broad all-atom angular plasticity. Alternative: ENS-specific over-sensitivity at rigid/buried sites.
- Examples needing caution: RNase Ser32 token modal0.67 and Ser50/Ser88 etc may have mixed effects; `2pu9_A` Met72/Arg75 border the missing-cofactor Cys cluster and may reflect apo relaxation.

**Tests:** raw higher-order backbone metrics independent of ENSEMBITS—neighbor relative orientations, local Cα PCA/correlated displacements, packing/contact rearrangements, backbone strain; compare against shuffled/undertrained encoder and alternative checkpoints. Does ENS-selective signal persist without tokenizer or with raw geometry?

### B2. SLAE-selective high / ENS low: backbone-silent chemical/sidechain plasticity?

- Count: **19** residues; enriched for exposed polar/charged sidechains: DHFR Arg33/Arg52/Lys58/Lys106/Lys109/Asp116/Glu118, RNase Arg39/Gln55/Gln60/Glu86/Asn103/Asp121, `2pu9_A` Gln13/Arg38/Glu103/Lys106 (plus a few others near threshold).
- Mean RSA0.415 vs other0.291; χ1 circular variance not elevated (0.634 vs0.645), so simple χ1 amplitude misses it.
- Raw SLAE angular percentile≈76.0; raw ENSEMBITS `BW_z` percentile≈35.0. SLAE embedding norm percentile≈24.6, radial-CV percentile≈65.2: chemical-environment vectors change angle/radius relative to a smaller mean norm.
- **Direct raw-coordinate support:** sidechain-heavy RMSF**1.813 Å** despite low Cα RMSF0.847 Å; sidechain−Cα RMSF**0.965 Å**, highest of all groups (others≈0.39–0.75). Raw sidechain RMSF correlates +0.257 with SLAE residual-z but only +0.059 with ENS residual-z; partial SLAE residual–sidechain mobility after Cα RMSF/χ1 controls is ρ +0.438 DHFR, +0.391 RNase, +0.219 `2pu9_A`.
- Physical hypothesis: real side-chain translational/rotamer/chemical-neighborhood dynamics missed by a backbone-only ensemble latent, especially at exposed charged residues. Alternative: functionally inert exposed-surface sidechain motion or all-atom force-field sensitivity.

**Tests:** raw χ1/χ2–χ3/χ4 rotamer state occupancy and transition networks (not just circular variance), hydrogen-bond lifetimes, salt-bridge switching, sidechain SASA/neighborhood chemical identity; check whether SLAE-only sites are enriched in known switch/regulatory sidechains or merely exposure.

### B3. Why disagreement matters

- Residual rank-shared variance is only ≈10–16%; most standardized rank variance is not shared. Top-decile overlap DHFR1/16, RNase6/12, `2pu9_A`6/11. Averaging is not lossless denoising.
- Signed disagreement is nearly uncorrelated with pooled RMSF/χ1/RSA/raw φψ/token metrics (|ρ|≤0.085), so it is structured beyond these first-order quantities.
- Direct raw sidechain mobility now supports a real physical difference between ENS-only (quiet sidechains) and SLAE-only (mobile sidechains with quiet backbone).
- Potential applications: dual-track residue annotation (backbone/packing heterogeneity vs sidechain/chemical plasticity), targeted selection of perturbation types, and representation-aware interpretation of simulations/force fields. Could also test whether discordance predicts different experimental observables (NMR sidechain vs backbone relaxation, HDX).

### B4. Temporal disagreement

**Initial temporal sweep completed.** For each protein×window×residue, `D_t=ENS_t−SLAE_t`; positive means ENS-dominant, negative SLAE-dominant. Files: `cross_model_temporal_disagreement_per_residue.csv`, `cross_model_temporal_disagreement_summary.json`.

- Across proteins mean |D_t|≈0.93–0.96; roughly39–40% of observations have |D_t|>1 and8–10%>2—disagreement is pervasive, not rare outliers.
- Persistent classes (≥12/17 windows one-side dominant): DHFR55 ENS/54 SLAE; RNase49/50; `2pu9_A`44/43. Intermittent both (≥4 windows each) counts76/42/39.
- Persistent ENS-dominant examples: DHFR Ile5/Ile94 (17/17), Asp79; RNase Ser32/Val118 (17/17); `2pu9_A` Arg75/Glu77/Met72/Met81/Cys50 around the cofactor-free cluster. Persistent SLAE-dominant examples: DHFR Asp127/Arg52/Lys106 (17/17), Glu129; RNase Ser77/Thr78/Gln55 (17/17); `2pu9_A` Gln13/Lys56/Ser45/Arg38. This aligns with the raw mobility split.
- **DHFR temporal handoff hypotheses:** Gly121 is SLAE-dominant14/17 windows (meanD−1.30), strongest early D_t down to−4.24, fading around windows10–12; Thr123 similar. Glu120 switches from SLAE-dominant early to ENS-dominant from window9 onward (D_t positive up to+2.48). Asn23 is ENS-dominant early/mid then SLAE-dominant late; Asn37 is strongly ENS-dominant first four windows then fades/flips toward SLAE-dominant; Leu24 is ENS-dominant mid then reverses late; His124 moves SLAE→ENS. This suggests possible time-dependent backbone-geometry vs sidechain/chemical-environment handoff around FG/Met20/C-terminal regions.
- **Caveat:** discovery-set only, three replicas, overlapping windows; D_t is a difference of noisy standardized residuals and may partly reflect window estimation variance. Temporal handoff is a Tier0 hypothesis, not proven allosteric communication. Confirm with independent trajectories/raw per-window sidechain geometry and guard against multiple comparisons.

## Evidence guardrails for both directions

- Agreement Tier 1 status is measurement-level candidate only; it does not upgrade DHFR temporal waves or `2pu9_A` function.
- Disagreement groups/thresholds are post hoc in three discovery enzymes; no external labels or formal enrichment yet. Keep Tier 0 until frozen held-out tests.
- Both models read the same trajectories; cross-model correlation is not independent experimental evidence. Model-specific training overlap/fold familiarity remains unaudited for SLAE.
- Raw sidechain RMSF and token metrics are conventional/related descriptors, not proof of mechanism. Functional importance requires external phenotype or perturbation.
- Report ENS-only, SLAE-only and both-high tracks separately in downstream benchmarking rather than optimizing only consensus.

## Files

- `05-analysis/results/slae_panel/cross_model_three_enzymes_report.md` — Agreement Tier 1 evidence and token controls.
- `05-analysis/results/slae_panel/cross_model_disagreement_report.md` — Disagreement full report including raw sidechain test.
- `05-analysis/results/slae_panel/cross_model_disagreement_per_residue.csv`
- `05-analysis/results/slae_panel/cross_model_disagreement_with_sidechain_mobility.csv`
- `05-analysis/results/slae_panel/raw_sidechain_mobility.csv`
