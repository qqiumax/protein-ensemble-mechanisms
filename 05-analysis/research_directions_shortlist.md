# Research directions shortlist

Date: 2027-01-01. Scope: all currently plausible directions after the GPT review `08-review/GPT-1-1.md`. Per user instruction, **only the disagreement / backbone–microenvironment decoupling suggestions are adopted** from that review; its proposed B/W decomposition, blocked-split audit and similar audit items are not part of this decision.

**Status overlay (refreshed 2027-01-01 after the χ1 axis-bug correction).** Statuses use corrected canonical results only (`REPORT.md`, `CONCISE_REPORT.md`, `research_directions_agree_disagree.md`, `results/slae_panel/*_summary.json`). ✅ = continue; ⚠️ = continue only narrowed/downgraded; ❌ = rejected or not supported as stated; ⏸ = deferred/conditional. Pre-correction numbers were removed from this file.

Notation: `E` = standardized ENSEMBITS continuous-latent residual; `A` = standardized SLAE angular-plasticity residual. Our signed convention is `D = E − A` (positive = ENS-dominant). GPT writes `(A−E)/√2`, which is simply the negative of ours scaled by `1/√2`; rankings/categories are unchanged. Common score `C=(E+A)/2`.

## Dual core

Two top-level directions run in parallel and are both first-class:

1. **Agreement / shared heterogeneity** — our current measurement-level **Tier 1 candidate signal** (already established across three enzymes). **[✅ CONTINUE — strongest track]**
2. **Disagreement / backbone–microenvironment decoupling** — the adopted GPT suggestion; new Tier 0 exploratory direction with raw-coordinate support, potentially highest biological upside. **[⚠️ CONTINUE only as narrowed Tier 0 exploratory; corrected support is weaker and mixed]**

Neither replaces the other. Agreement is the robust existing result; disagreement/complementarity is the new frontier.

## Priority 1 — Agreement / shared heterogeneity (our current Tier 1 candidate) — ✅ CONTINUE

**Status:** Tier 1 candidate signal at measurement level; three non-homologous enzymes, positive after token controls. Corrected full-trajectory residual Spearman DHFR +0.274, RNase A +0.390, `2pu9_A` +0.374; token-adjusted partial +0.274/+0.220/+0.248 with 95% CIs excluding zero; 51/51 protein×window correlations positive. Effects moderate. Not Tier 2/mechanism.

**Questions/uses:**

- What shared physical motion underlies the common residual beyond RMSF/χ1/RSA? Test coupled backbone–sidechain collective behavior and loop/interface packing. **[✅ OPEN — RMSF/χ1/RSA/raw φψ rejected as a complete explanation; tokens explain part of RNase/2pu9 but not all; physical origin not yet identified]**
- Validate the common score against independent experimental/local dynamics measures: NMR order parameters/relaxation, HDX protection, or curated functional/allosteric labels (check coverage/timescale first). **[✅ OPEN — not yet started; coverage check pending]**
- Test on held-out non-homologous panel proteins with frozen definitions; report incremental value over RMSF/RSA and single-model scores. **[✅ OPEN — not yet started; remaining 21 panel proteins frozen pipeline]**
- Use common component C as robust consensus for simulation QC and perturbation triage; compare consensus against ENS-only/SLAE-only in downstream benchmarks. **[⚠️ CONTINUE only as hypothesis/in-sample triage; in-sample consensus tables exist but no external superiority over RMSF/RSA or single-model scores yet]**
- Explicitly monitor shared-high flexible/exposed/token-unstable regions vs shared-low stable negative controls. **[✅ OPEN — both-high partly described as flexible/exposed with lower token agreement; shared-low negative controls not yet systematically analysed]**

## Priority 2 — Disagreement / backbone–microenvironment decoupling (new exploratory direction from GPT review) — ⚠️ CONTINUE narrowed, Tier 0 only

**Status:** Tier 0 exploratory; already opened. Corrected groups (n=393): both-high 20, ENS-only 18, SLAE-only 19, other 336. Residual rank-shared variance is only ≈7.5–15.2%; the disagreement phenomenon survives. Physical interpretation weakened after correction: pooled raw sidechain-heavy RMSF is ENS-only 1.284 < other 1.402 < both-high 1.605 < SLAE-only 1.643 Å, but `2pu9_A` reverses slightly (SLAE-only 1.342 < ENS-only 1.379) and residual–sidechain ρ is only +0.172 for SLAE vs +0.017 for ENS.

**Question:** Do backbone-level ensemble geometry and all-atom local chemical environment capture coupled and decoupled components of local heterogeneity?

**Four descriptive states (provisional thresholds):** shared-high (E↑A↑), ENS-dominant (E↑A↓), SLAE-dominant (E↓A↑), shared-low (E↓A↓). Treat as continuous scores `C,D`; test monotonic transforms and threshold sensitivity—not an established taxonomy.

**How to test physically:**

- **SLAE-dominant [⚠️ narrowed]:** rotamer **transition frequency** is rejected as the explanation (χ1 flip rates ENS-only≈0.470 vs SLAE-only≈0.464 /ns; χ2/χ3 rates sparse/noisy, residual correlations near zero). Corrected χ1 circular variance is not elevated (SLAE-only 0.179 vs ENS-only 0.169, both-high 0.257, other 0.195). Raw sidechain-heavy RMSF gives pooled, non-universal support for a side-chain displacement component (corrected means above). **Corrected χ2/χ3 amplitude/occupancy re-audit done:** pooled SLAE-only has higher χ2 circular variance (0.440 vs ENS-only 0.311, other 0.317; n=15/13/207) and χ3 (0.722 vs 0.470, other 0.585; n=9/4/80), higher occupancy entropy (χ2 0.610 vs 0.464/0.485; χ3 0.859 vs 0.586/0.749); both-high χ2 is similarly high (0.444 amplitude, 0.637 entropy). But bootstrap CIs for amplitude differences include zero, both-high is equally wide for χ2, DHFR reverses for χ2 (ENS 0.432>SLAE 0.382), RNase drives the pooled elevation, χ3 n is tiny, and correlations with residuals are weak (χ2 ρ ENS −0.021 / SLAE +0.141; χ3 −0.176/+0.063) while tracking raw sidechain RMSF/RSA. **Matched-control/permutation reanalysis done (2027-01-01, `matched_control_reanalysis.md`):** SLAE-only is nominally enriched for charged residues (9/19=47.4% vs other 77/336=22.9%, Fisher OR 3.03 p=.0249, within-protein permutation p=.0262, uncorrected small n); ENS-only not enriched. Raw sidechain RMSF direction is estimator-dependent: matched same-protein/type controls +0.311 Å [CI +0.068,+0.602], all same-type controls +0.204 [−0.074,+0.557], OLS adjusted +0.122 [−0.026,+0.270] p=.105; RSA excess collapses adjusted (+0.001). For χ2 amplitude, SLAE-only sequential OLS is nominally positive after residue type/exposure (M1 +0.102 [+0.004,+0.200], M2 +0.092 [+0.009,+0.176]) but drops to +0.043 [−0.035,+0.121] p=.28 after adding raw sidechain RMSF; χ2 entropy M3 +0.033 [−0.060,+0.126]; χ3 null after residue-type adjustment (amplitude +0.030 [−0.164,+0.223]; entropy +0.051 [−0.081,+0.183]). Nearest controls reproduce higher SLAE-only χ2 amplitude/entropy (+0.162/+0.169, CIs exclude 0) but remain ≈0.23 Å less mobile than targets, so do not isolate beyond conventional mobility. Verdict: weak pooled longer-torsion signal is **not established beyond residue type/protein/exposure/backbone mobility/χ1**; χ2 amplitude/occupancy at most a candidate for prospective matched/perturbation tests. **Round 3 systematic raw polar/packing proxies give no positive SLAE-only chemical-network signal:** side-chain polar partner count raw SLAE-only 0.648 (n=15) vs other 0.838 (174); adjusted −0.054 [−0.341,+0.232] p=.711; matched −0.349 [−0.719,+0.042]; persistent polar partners adjusted −0.165 [−0.434,+0.104], matched −0.533 [−1.089,−0.022] (lower, not higher; controls less mobile SMD≈0.37). Proxy ignores direction/angles/protonation so does not rule out directional rewiring, just no positive support. Packing contacts: raw SLAE-only fewer partners (1.857 vs other2.784, diff −0.926 [−1.480,−0.305], perm p=.043; persistent 1.741 vs2.870, −1.129 [−1.769,−0.399], p=.026) and both-high lower, but adjusted OLS collapses (SLAE-only partner count +0.010 [−0.302,+0.323], persistent −0.087 [−0.522,+0.347]) because packing tracks RSA (−0.877)/mobility—raw deficit reflects exposed/flexible residues, not group-specific packing. Thus H-bond network reorganization/side-chain contacts/local packing remain **unsupported as SLAE-only-specific** beyond conventional structure; higher-order/other raw readouts would need new hypotheses.
- **ENS-dominant [⚠️ narrowed]:** secondary-structure **switching** (DSSP transitions) is not supported broadly: transitions are rare, only few outliers (DHFR Ile94/Asp131, RNase His12, `2pu9_A` Arg75); both-high median 0. Higher-order backbone geometry/collective motion, backbone contact rearrangements, relative positioning of neighbouring secondary elements remain untested candidates. Also explicitly test representation-specific sensitivity/artefact (shuffled/undertrained encoders, alternative checkpoint, raw heavy-atom collective coordinates) in parallel. **Matched-control reanalysis:** the raw "quiet sidechains" signature of ENS-only does not survive controls (unadjusted −0.118 Å, perm p=.533; nearest matched +0.028 [−0.093,+0.160]; all same-type −0.145 [−0.343,+0.044]; OLS adjusted −0.068 [−0.161,+0.026] p=.156); RSA/CA RMSF adjusted effects cross zero. ENS-only raw-coordinate separation is weak/not robust—do not use it as a confirmed physical signature. **Round 3 systematic raw contact proxies give one new exploratory lead:** ENS-only backbone N(non-PRO)–O proxy degree (≤3.5 Å, |i−j|≥2, P100) is higher than controls—raw mean 1.994 vs other 1.729 (unadjusted diff +0.265 [−0.086,+0.624], within-protein perm p=.335 ns), covariate-adjusted OLS +0.428 [+0.025,+0.830] p=.037 (n=393; full model +0.429 p=.038), nearest same-protein/type controls on RSA+CA differ +0.877 [+0.327,+1.394], 13/18 pairs positive, per-protein 3dau +0.580, 7rsa +1.693, 2pu9 +0.249; all same-type controls +0.508 [+0.042,+0.949]. Distance-only proxy, one of many metrics, n=18, controls do not match secondary structure → hypothesis only: ENS-only residues may be unusually embedded in backbone N–O coordination for their type/exposure/backbone flexibility; not mechanism or confirmed H-bond network. Higher-order backbone geometry/artefact tests remain; both-high shows lower backbone donor occupancy adjusted (−0.223 [−0.384,−0.062]) consistent with flexible consensus loops.
- **Shared-high / shared-low [⚠️ narrowed]:** both-high partly selects flexible, partly exposed regions with lower L0 half-set agreement (0.665 vs other 0.712); it is a robustness core, not a pure token artefact and not a validated functional class. Averaging erases model-exclusive signals (buried ENS-only DHFR Ile5/Ile94, `2pu9_A` Met72/Pro71; exposed ENS-only RNase Ser32, `2pu9_A` Arg75; SLAE-only DHFR Lys106/Glu129/Asp127, RNase Arg39/Gln60, `2pu9_A` Arg38). Do not use a single average score as the only readout; use three tracks (consensus / ENS-selective / SLAE-selective) and add matched controls (residue type, RSA, RMSF, termini). Shared-low stable negative controls not yet systematically analysed.

**Immediate deliverable:** residue×window maps of C and D, per-protein scatter plots, four-category table, raw-observable validation of each category. Do not fit a supervised classifier with only three proteins.

## Priority 3 — Temporal decoupling / “microenvironmental priming” lead–lag (direct extension of Disagreement) — ⚠️ CONTINUE only as exploratory description; SLAE-first priming not supported

**Status:** Tier 0 hypothesis. Corrected descriptions: mean|D_t| DHFR 0.979, RNase 0.954, `2pu9_A` 0.945; many persistent/intermittent residues. Non-overlapping-window sensitivity (5 coarse windows) preserves the qualitative picture (mean|D| 0.991/0.943/0.927; ENS-dominant fractions 0.482/0.513/0.502): DHFR Gly121 early SLAE-dominant (14/17 full windows), Glu120 switches SLAE→ENS from window9, Asn37 early ENS fades, His124 early SLAE→late ENS. An exploratory DHFR lag cross-correlation `corr(A_t,E_{t+lag})` (positive lag = SLAE leads ENS, 5 ns steps, overlapping windows) instead gave **descriptive ENS→SLAE lead** in Met20-end 22–26 and C-term 142–150 (negative lags stronger), no clear lead in FG 119–123; per-residue post-hoc candidates are selection-biased. No universal SLAE-first priming or temporal-wave law. Not proven precedence; independent trajectories pending.

**Question:** Can local all-atom microenvironment change anticipate, accompany, or follow backbone ensemble divergence?

**How:**

1. For each residue/region construct time series `E(t), A(t)` from non-overlapping windows or continuous windowed estimates.
2. Compute lagged cross-correlation / lag `τ* = argmax_τ Corr(A(t), E(t+τ))` with explicit sign convention; report the full lag curve and uncertainty, not only the maximizing lag.
3. Avoid inferring order from overlapping20 ns windows: use non-overlapping windows and temporal-block resampling; most importantly replicate in independent trajectories.
4. Co-time raw stages: χ1/χ2 rotamer switches, hydrogen-bond persistence/loss, local contact rearrangements, backbone φψ/secondary structure/neighbor-element geometry. Test whether SLAE lead is mirrored by raw sidechain→backbone ordering.
5. Expect region dependence (DHFR FG/C-terminal profiles differ); do not impose a universal chemical-first sequence.

**Caveat:** current Gly121 SLAE-early vs ENS FG-core-late comparison is across different residues/regions and discovery-set windows; it motivates, not establishes, lag causality.

## Priority 4 — Predictive local rearrangement / local unfolding (exploratory extension of temporal Disagreement) — ⏸ DEFERRED / CONDITIONAL

**Status:** Not started. Not rejected, but only viable after raw event definitions/frequencies and physical meaning are established; "high residual = local unfolding" cannot be claimed without prospective event validation.

**Question:** Do early E/A/C/D changes predict subsequent local structural rearrangement or destabilization better than conventional descriptors?

**How:**

- Define future events from raw coordinates: persistent native-contact loss, secondary-structure disruption, sustained SASA change; start with “local structural rearrangement” because true unfolding may be rare in100 ns ATLAS.
- Predict at fixed future horizon from past features only; compare conventional RMSF/RSA/χ1/χ2/contact density versus + E, A, C, D.
- Evaluate on held-out trajectories/proteins (leave-one-family-out), with precision-recall/calibration/CI; report whether representation scores add incremental value.
- Do not claim local-unfolding prediction until event frequency and prospective performance are established.

## Priority 5 — Simulation-quality diagnosis / artifact separation — ⚠️ CONTINUE as applied QC only, not biological novelty

**Status:** Tier 0 applied hypothesis with concrete cases: RNase global latent drift tracks raw RMSD≈0.97/global φψ≈0.80 and may be simulation relaxation; `2pu9_A` localized anomaly sits in cofactor-free/free-thiol cluster and the R3 Cys78 cluster collapse is an alternative artefact explanation. "High BW/high residual automatically = functional/novel mechanism" is rejected; "2pu9 cluster proves native redox/FeS dynamics" is rejected/downgraded (protein-only free CYS, no FeS/disulfide geometry, Cys50–Cys80 SG>3 Å all frames).

**How:** separate global baseline `G(t)=median BW_z` from residue-specific residual `L(i,t)`; compare apo/holo, cofactor-present/absent, oxidized/reduced or different force fields/starting structures. Test whether local E/A/C/D elevation flags incomplete chemical environments or local relaxation. Practical QC application, not primary biological novelty.

## Priority 6 — Experimental external validation (supports both C and D) — ✅ CONTINUE; not yet started

**Status:** Open, highest-value downstream test. NMR/HDX coverage check not yet run; no external benchmark has been attempted. Suggested first tractable target: curated functional/allosteric labels on held-out proteins with frozen score and matched baselines (RSA/RMSF/residue type/termini/single-model scores).

**How:** match held-out proteins to independent NMR S²/relaxation (e.g. AF-NMR-NMA, after coverage check), HDX protection (e.g. Start2Fold), or curated functional/allosteric annotations. Ask specifically whether SLAE-dominant D residues align with sidechain/chemical dynamics and ENS-dominant D residues with backbone dynamics; compare against conventional descriptors and existing predictors. Coverage and timescale mismatch must be checked before making claims.

## Deprioritized / do not lead with

- Strict discrete rDET as the central result. **[❌ REJECTED/downgraded — sparse: DHFR 1/159, RNase 15/124, `2pu9_A` 9/110; partly circular with continuous latent of the same encoder]**
- Another token-instability-vs-flexibility correlation only. **[⛔ DROP as standalone direction — keep only as artifact/robustness audit. Tokens alone do not explain all convergence (token-adjusted partials remain positive), but RNase/2pu9 are substantially attenuated: L0 rarity vs ENS residual +0.541/+0.373 vs +0.030 DHFR]**
- Universal temporal-wave law. **[❌ NOT SUPPORTED as stated — corrected DHFR exploratory lag is region-dependent; in Met20-end and C-term the descriptive lead is ENS→SLAE, FG no clear lead; overlapping windows and 3 discovery trajectories only]**
- Immediate allosteric-site predictor claim without external benchmark. **[⏸ PARK — in-sample discovery only; no external label comparison yet]**
- “High residual = local unfolding” without event validation. **[❌ NOT SUPPORTED as a claim now; conditional exploratory P4 only after raw event frequency and prospective prediction are established]**

## Suggested short execution order

**Progress markers:** Step 1 partly done: corrected C/D maps, group tables, raw side-chain mobility, rotamer transition rates, DSSP switching, DHFR H-bond distance-proxy lifetimes, corrected χ1/χ2/χ3 amplitude/occupancy re-audit and matched-control/permutation/covariate-adjusted reanalysis completed; non-overlapping-window sensitivity and exploratory DHFR lag completed (still Tier 0). Matched-control results weaken raw-signature interpretations: ENS-only raw quiet sidechains not robust; SLAE-only charged enrichment nominal and longer-torsion χ2/χ3 signal largely explained by conventional mobility/exposure/residue type. Round 3 systematic raw backbone H-bond/polar/packing proxy scan across all residues completed: backbone coordination adjusted/matched positive for ENS-only is a new exploratory lead; SLAE-only polar/packing raw signals largely conventional or opposite direction. Higher-order backbone geometry remains; systematic H-bond/contact proxies done. Independent-trajectory replication pending. Step 2 protocol freeze for C/D still to be versioned before expansion. Step 3 NMR/HDX coverage check not yet done. Steps 4–5 not started.

1. **Now, on existing data:** keep advancing Agreement (external validation, downstream common-score utility, held-out panel) and Disagreement in parallel; finalize continuous C/D maps and four-state tables; test higher-order raw backbone observables for ENS-dominant and χ2/H-bond/sidechain packing for SLAE-dominant; replace overlapping-window lag hints with non-overlapping-window cross-correlation analysis (explicitly exploratory until independent trajectories).
2. **Freeze before expansion:** versioned protocol for C, D, four states, lag sign/convention, physical tests and evaluation metrics.
3. **Parallel with running DHFR MD:** external coverage check for NMR/HDX on the24-protein panel; no new big MD project yet beyond the frozen DHFR validation already running.
4. **Held-out expansion:** remaining21 panel proteins with frozen pipeline, family-level separation, construct-artifact check; evaluate C and D separately across proteins with protein/trajectory-level uncertainty.
5. **Prospective predictive test:** only after event frequencies and physical meaning established, compare conventional features versus conventional + C/D for future local rearrangement.
