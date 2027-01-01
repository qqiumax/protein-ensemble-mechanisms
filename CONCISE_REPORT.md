# Protein Ensemble Mechanisms — Concise Status Report

**Date:** 2027-01-01  
**Status:** interim, exploratory, not peer reviewed. No result has reached Tier 2, and no biological mechanism is confirmed.

> **Correction notice (2027-01-01, later update):** an axis bug was found and fixed in the χ1 circular-variance covariate. Corrected core Tier 1 full-trajectory Spearman values are DHFR +0.274, RNase A +0.390, `2pu9_A` +0.374; token-adjusted partials +0.274/+0.220/+0.248 (CIs exclude zero). The three-enzyme Tier 1 candidate survives, and corrected discovery DHFR region envelopes remain qualitatively unchanged. Exact agreement/disagreement group counts, temporal-handoff values and raw sidechain partial correlations in the body below are from the earlier covariate version and are pending rebuild; do not cite those secondary numbers until refreshed. See `05-analysis/results/slae_panel/cross_model_partial_token_controls_corrected.json` and discovery log correction entries.

## Bottom line

The strongest **methodological/measurement-level** result is now a **Tier 1 candidate signal**: the continuous ENSEMBITS latent residual is reproducible across independent split seeds and converges with independently pretrained SLAE plasticity residuals in three non-homologous enzymes. This is a moderate, partly token-coupled correlation—not proof of function or mechanism.

The most attractive **protein-specific** result remains the **DHFR time-wave pattern**, but it is still **Tier 0**. Its prediction was frozen before validation data existed; new independent E. coli DHFR trajectories are running and no validation result exists yet.

## Evidence grading used here

- **Tier 0 — lead:** exploratory observation, often single-protein/post hoc; useful for hypotheses only.
- **Tier 1 — candidate signal:** stable to resampling, not exhausted by obvious trivial confounds, supported by at least one relatively independent orthogonal readout, and replicated in the same direction in at least two proteins/independent datasets with effect sizes.
- **Tier 2 — validated/generalizable signal or mechanism evidence:** held-out protein or independent trajectories/force fields/experiments reproduce it, and/or external functional enrichment exceeds matched baselines, and/or perturbation produces the predicted functional/dynamic change.

## Current conclusions by tier

### Tier 1 candidate — continuous ENSEMBITS latent residual (measurement level only)

**Claim.** After local Cα-RMSF/χ1/RSA adjustment, residue-level continuous ENSEMBITS latent divergence has a reproducible residual component shared with independently pretrained all-atom SLAE angular-plasticity residuals.

| Protein | Residues | SLAE residual vs ENSEMBITS residual, Spearman (bootstrap 95% CI) | Positive 20 ns windows | Token-adjusted partial ρ (95% CI) |
|---|---:|---:|---:|---:|
| E. coli DHFR `3dau_A` | 159 | +0.321 (0.175–0.453) | 17/17 | +0.339 (0.198–0.475) |
| FTR catalytic chain `2pu9_A` | 110 | +0.355 (0.158–0.525) | 17/17 | +0.213 (0.031–0.384) |
| Bovine RNase A `7rsa_A` | 124 | +0.394 (0.231–0.535) | 17/17 | +0.234 (0.068–0.393) |

**Why Tier 1:** continuous `BW_z` rankings are stable to independent split seeds (DHFR ρ≈0.979; RNase ρ≈0.985); conventional covariates, raw φψ variance, residue type/termini and nine same-encoder token metrics were tested; SLAE residual convergence replicates in three different non-homologous enzymes.

**Important limitations:** Effects are moderate. Token metrics explain part of the RNase/2pu9 signal; all nine metrics combined attenuate cross-model ρ to ≈0.21–0.34, though CIs remain above zero. ENSEMBITS and SLAE read the same trajectories, so convergence may reflect shared physical motion. SLAE training overlap is unaudited. The same-encoder rDET→`BW_z` association is partly circular and is **not** used as confirmation.

### Tier 0 — DHFR time-resolved residual waves (most attractive specific result)

In discovery ATLAS `3dau_A` R1–R3, the windowed ENSEMBITS residual showed sequential envelopes over:

- Met20-end 22–26: rises early/mid, peaks ≈36–55 ns, later declines;
- FG-core 119–123: low early, turns positive, peaks ≈61–80 ns;
- C-terminal 142–150: rises early and remains elevated.

The pattern was robust to independent split seeds and 10 vs 20 ns windows. Region timing did not simply follow regional RMSF. Same-window raw outputs aligned: inter-loop minimum Cα distance between 22–26 and 142–150 showed replica-dependent closed/open separation; raw φ/ψ replica divergence correlated with residual envelopes (FG-core ρ≈+0.895; Met20-end ≈+0.576; C-term ≈+0.605).

**Why still Tier 0:** regions/phases were selected after seeing residual peaks and checked in the same trajectories. This is strong internal coherence, not independent validation. Predictions are frozen in `05-analysis/frozen_predictions/dhfr_time_envelopes_v1.json`; new E. coli DHFR trajectories are the held-out test.

### Tier 0 — RNase A temporal regime and persistent hotspots

RNase A median `BW_z` rises from ≈1.24 to ≈2.9 across time windows with highly persistent residue rankings. The global rise is largely conventional drift: it tracks mean raw Cα RMSD (Spearman ≈0.966) and global raw φψ divergence (≈0.801). Persistent residual hotspots include Gln101, Val118, Ser32 and others; they overlap SLAE hotspots (e.g. Ser15, Gln28, Asp14, Gln101). They are hypothesis-generating, not a new global mechanism; global `BW_z` elevation must not be equated with functional dynamics.

### Tier 0, substantially weakened — `2pu9_A` active-site cluster

ENSEMBITS high-residual/strict-rDET residues and SLAE high residuals converge on Glu77–Met81, including annotated redox/Fe–S-site residues Cys78/His79/Cys80. However, CPU raw-geometry audit shows the protein-only ATLAS trajectories contain free CYS thiols and no Fe–S cofactor. Cys50–Cys80 Sγ–Sγ medians are ≈4.2/5.0/4.1 Å (R1/R2/R3), with zero fraction below 3 Å; the Cys78 cluster collapses in R3 relative to R1/R2. The high signal may therefore reflect **cofactor-free local relaxation**, not native holoenzyme/redox dynamics. Functional interpretation requires holo/oxidized-state simulation or experiments.

### Tier 0 / downgraded or negative findings

- **Strict discrete L0 rDET is sparse and unstable as a primary signal:** DHFR 1/159, RNase 15/124, `2pu9_A` 9/110. DHFR's only hit, Glu80, is not a high continuous-residual site. Treat discrete tokens as auxiliary, not the main readout.
- **Continuous latent residual is not simple local flexibility:** across the three new enzymes, raw full-trajectory φ+ψ circular variance correlates with latent residual z at only +0.175 (DHFR), −0.091 (RNase) and −0.309 (`2pu9_A`). This supports non-redundancy with coarse torsion variance, not functionality.
- **SLAE raw plasticity is partly conventional:** it correlates with Cα RMSF/RSA; only the SLAE residual is used for cross-model convergence.
- **Global `BW_z` scale can report ordinary drift:** RNase demonstrates that a rising whole-protein latent-divergence curve can largely track raw structural relaxation.
- **No universal temporal law:** DHFR shows localized waves; RNase shows global drift plus persistent hotspots; `2pu9_A` shows a persistent cluster with moderate late drift. These are descriptive regime differences.

## Cross-cutting audits

- The six analyzed proteins are pairwise non-homologous (global sequence identity 0–11.5%; distinct ECOD families).
- Exact target PDB IDs are absent from both BioEmu-CATH training archives (1,043 + 50 domain directories) and all 16,972 MISATO split IDs. This rules out direct exact-ID overlap only; homolog/CATH H-superfamily overlap and SLAE training overlap remain unresolved.
- Initial bounded literature scan found closely related prior work: TokenMD shows structure-token semantic redundancy/synonyms recapitulate flexibility; structure-tokenizer benchmarks and PLM allosteric-residue prediction are active fields. The plausible novelty is narrow: a controlled cross-representation continuous-residual convergence result, not a new concept or mechanism.

## Immediate next steps

1. **Complete the frozen DHFR validation.** New explicit-solvent E. coli DHFR trajectories are running sequentially on one OpenMM CUDA worker (amber14/TIP3P, 300 K/1 bar, fresh velocities/solvent). At 2027-01-01 20:48, seed20271101 was at ≈46.3 ns/100 ns, ≈200 ns/day. Six queued seeds form only two non-overlapping triplicate cohorts; the frozen cohort-level sign-flip plus Holm rule needs at least six cohorts (18 trajectories) all positive for minimum adjusted p<0.05. Additional seeds are required. Second starting structure 1RX7 (Cα RMSD≈1.37 Å from discovery start) and CHARMM36/TIP3P build were CPU-validated, but second-condition dynamics is not yet running.
2. **After completion, run only the frozen analysis** (`run_frozen_dhfr_validation.py`): three primary contrasts, template shape, raw φψ/contact associations, negative controls, cohort-level CIs and Holm-adjusted tests. Report independent replication honestly even if underpowered; do not reselect regions/windows.
3. **Move the Tier 1 candidate toward Tier 2:** test the frozen cross-model consensus score in genuinely held-out non-homologous proteins; compare against external allosteric/regulatory-site labels and matched RMSF/RSA/residue-type controls; require added value beyond single-model scores and existing predictors. Longer-term, test cryptic-pocket labels or mutation-effect data.
4. **Prioritize experiments with plausible impact.** DHFR loop-interface sites are natural candidates for perturbation/NMR/HDX tests; RNase polar loop hotspots are secondary. `2pu9_A` should wait for holo/redox-state validation. Current in-sample consensus rankings (DHFR: Asp142/Gly121/Asp122/Ala143/Asn23/Ser150; RNase: Gln101/Ser15/Gln28/Asp14) are hypothesis-generating only.
5. **Practical near-term downstream use:** the cross-model heterogeneity score can serve as a simulation QC/triage metric for local relaxation or missing-cofactor artifacts, while external predictive utility is being established.

## Key references and internal records

- Full report: `REPORT.md`; discovery history: `05-analysis/discovery_log.md`.
- Frozen DHFR prediction: `05-analysis/frozen_predictions/dhfr_time_envelopes_v1.json`.
- Cross-model evidence: `05-analysis/results/slae_panel/cross_model_three_enzymes_report.md`.
- CPU geometry audits: `05-analysis/results/cpu_geometry_2pu9/README.md`; `05-analysis/results/cpu_dihedral_audit/README.md`.
- Downstream plan/novelty scan: `05-analysis/tier1_downstream_uses.md`; `05-analysis/novelty_scan_2027-01-01.md`.
- ENSEMBITS: Shi & Oliver, arXiv:2605.13789. SLAE: Chen et al., DOI 10.1101/2025.10.03.680398. TokenMD: Liu et al., arXiv:2511.10056.
