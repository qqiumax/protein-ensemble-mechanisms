# Research directions shortlist

Date: 2027-01-01. Scope: all currently plausible directions after the GPT review `08-review/GPT-1-1.md`. Per user instruction, **only the disagreement / backbone–microenvironment decoupling suggestions are adopted** from that review; its proposed B/W decomposition, blocked-split audit and similar audit items are not part of this decision.

Notation: `E` = standardized ENSEMBITS continuous-latent residual; `A` = standardized SLAE angular-plasticity residual. Our signed convention is `D = E − A` (positive = ENS-dominant). GPT writes `(A−E)/√2`, which is simply the negative of ours scaled by `1/√2`; rankings/categories are unchanged. Common score `C=(E+A)/2`.

## Dual core

Two top-level directions run in parallel and are both first-class:

1. **Agreement / shared heterogeneity** — our current measurement-level **Tier 1 candidate signal** (already established across three enzymes).
2. **Disagreement / backbone–microenvironment decoupling** — the adopted GPT suggestion; new Tier 0 exploratory direction with raw-coordinate support, potentially highest biological upside.

Neither replaces the other. Agreement is the robust existing result; disagreement/complementarity is the new frontier.

## Priority 1 — Agreement / shared heterogeneity (our current Tier 1 candidate)

**Status:** Tier 1 candidate signal at measurement level; three non-homologous enzymes, positive after token controls. Not Tier 2/mechanism.

**Questions/uses:**

- What shared physical motion underlies the common residual beyond RMSF/χ1/RSA? Test coupled backbone–sidechain collective behavior and loop/interface packing.
- Validate the common score against independent experimental/local dynamics measures: NMR order parameters/relaxation, HDX protection, or curated functional/allosteric labels (check coverage/timescale first).
- Test on held-out non-homologous panel proteins with frozen definitions; report incremental value over RMSF/RSA and single-model scores.
- Use common component C as robust consensus for simulation QC and perturbation triage; compare consensus against ENS-only/SLAE-only in downstream benchmarks.
- Explicitly monitor shared-high flexible/exposed/token-unstable regions vs shared-low stable negative controls.

## Priority 2 — Disagreement / backbone–microenvironment decoupling (new exploratory direction from GPT review)

**Status:** Tier 0 exploratory; already opened. Full-trajectory three-enzyme groups and raw sidechain mobility support existed before this review.

**Question:** Do backbone-level ensemble geometry and all-atom local chemical environment capture coupled and decoupled components of local heterogeneity?

**Four descriptive states (provisional thresholds):** shared-high (E↑A↑), ENS-dominant (E↑A↓), SLAE-dominant (E↓A↑), shared-low (E↓A↓). Treat as continuous scores `C,D`; test monotonic transforms and threshold sensitivity—not an established taxonomy.

**How to test physically:**

- **SLAE-dominant:** raw χ2 rotamer transition frequency/occupancy, hydrogen-bond network reorganization, side-chain contact changes, local packing; current raw sidechain-heavy RMSF supports a real sidechain-motion component (mean1.813 Å vs ENS-only1.222 Å).
- **ENS-dominant:** raw backbone dihedral distributions/collective motion, backbone contact rearrangements, secondary-structure transitions, relative positioning of neighboring secondary elements. Existing coarse φψ circular variance is weak; need higher-order/collective geometry, not another χ1 mean.
- **Shared-high / shared-low:** common flexible loop behavior vs stable-environment negative controls; check whether average consensus adds downstream value without erasing model-specific signals.

**Immediate deliverable:** residue×window maps of C and D, per-protein scatter plots, four-category table, raw-observable validation of each category. Do not fit a supervised classifier with only three proteins.

## Priority 3 — Temporal decoupling / “microenvironmental priming” lead–lag (direct extension of Disagreement)

**Status:** Tier 0 hypothesis; preliminary persistent dominance/handoff exists (DHFR Gly121 SLAE-dominant early14/17 windows; Glu120 switches SLAE→ENS from window9; etc.). Not proven precedence.

**Question:** Can local all-atom microenvironment change anticipate, accompany, or follow backbone ensemble divergence?

**How:**

1. For each residue/region construct time series `E(t), A(t)` from non-overlapping windows or continuous windowed estimates.
2. Compute lagged cross-correlation / lag `τ* = argmax_τ Corr(A(t), E(t+τ))` with explicit sign convention; report the full lag curve and uncertainty, not only the maximizing lag.
3. Avoid inferring order from overlapping20 ns windows: use non-overlapping windows and temporal-block resampling; most importantly replicate in independent trajectories.
4. Co-time raw stages: χ1/χ2 rotamer switches, hydrogen-bond persistence/loss, local contact rearrangements, backbone φψ/secondary structure/neighbor-element geometry. Test whether SLAE lead is mirrored by raw sidechain→backbone ordering.
5. Expect region dependence (DHFR FG/C-terminal profiles differ); do not impose a universal chemical-first sequence.

**Caveat:** current Gly121 SLAE-early vs ENS FG-core-late comparison is across different residues/regions and discovery-set windows; it motivates, not establishes, lag causality.

## Priority 4 — Predictive local rearrangement / local unfolding (exploratory extension of temporal Disagreement)

**Question:** Do early E/A/C/D changes predict subsequent local structural rearrangement or destabilization better than conventional descriptors?

**How:**

- Define future events from raw coordinates: persistent native-contact loss, secondary-structure disruption, sustained SASA change; start with “local structural rearrangement” because true unfolding may be rare in100 ns ATLAS.
- Predict at fixed future horizon from past features only; compare conventional RMSF/RSA/χ1/χ2/contact density versus + E, A, C, D.
- Evaluate on held-out trajectories/proteins (leave-one-family-out), with precision-recall/calibration/CI; report whether representation scores add incremental value.
- Do not claim local-unfolding prediction until event frequency and prospective performance are established.

## Priority 5 — Simulation-quality diagnosis / artifact separation (existing practical direction)

**Status:** Tier 0 applied hypothesis with concrete cases: RNase global latent drift tracks raw RMSD/φψ; `2pu9_A` localized anomaly sits in cofactor-free/free-thiol cluster. 

**How:** separate global baseline `G(t)=median BW_z` from residue-specific residual `L(i,t)`; compare apo/holo, cofactor-present/absent, oxidized/reduced or different force fields/starting structures. Test whether local E/A/C/D elevation flags incomplete chemical environments or local relaxation. Practical QC application, not primary biological novelty.

## Priority 6 — Experimental external validation (supports both C and D)

**How:** match held-out proteins to independent NMR S²/relaxation (e.g. AF-NMR-NMA, after coverage check), HDX protection (e.g. Start2Fold), or curated functional/allosteric annotations. Ask specifically whether SLAE-dominant D residues align with sidechain/chemical dynamics and ENS-dominant D residues with backbone dynamics; compare against conventional descriptors and existing predictors. Coverage and timescale mismatch must be checked before making claims.

## Deprioritized / do not lead with

- Strict discrete rDET as the central result (sparse, partly circular with continuous latent).
- Another token-instability-vs-flexibility correlation only.
- Universal temporal-wave law.
- Immediate allosteric-site predictor claim without external benchmark.
- “High residual = local unfolding” without event validation.

## Suggested short execution order

1. **Now, on existing data:** keep advancing Agreement (external validation, downstream common-score utility, held-out panel) and Disagreement in parallel; finalize continuous C/D maps and four-state tables; test higher-order raw backbone observables for ENS-dominant and χ2/H-bond/sidechain packing for SLAE-dominant; replace overlapping-window lag hints with non-overlapping-window cross-correlation analysis (explicitly exploratory until independent trajectories).
2. **Freeze before expansion:** versioned protocol for C, D, four states, lag sign/convention, physical tests and evaluation metrics.
3. **Parallel with running DHFR MD:** external coverage check for NMR/HDX on the24-protein panel; no new big MD project yet beyond the frozen DHFR validation already running.
4. **Held-out expansion:** remaining21 panel proteins with frozen pipeline, family-level separation, construct-artifact check; evaluate C and D separately across proteins with protein/trajectory-level uncertainty.
5. **Prospective predictive test:** only after event frequencies and physical meaning established, compare conventional features versus conventional + C/D for future local rearrangement.
