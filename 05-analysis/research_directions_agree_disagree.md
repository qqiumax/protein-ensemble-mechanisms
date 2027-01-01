# Research directions: AGREEMENT and DISAGREEMENT (corrected χ1 version)
Date: 2027-01-01. Both are first-class directions. Values below use corrected per-residue χ1 covariates and overwrite old pre-correction notes.

## Direction A — AGREEMENT: Tier 1 candidate signal (measurement level)
- After correcting χ1, ENSEMBITS continuous-latent residual-z and SLAE angular-plasticity residual-z correlate positively in three non-homologous enzymes: DHFR +0.274, RNase A +0.390, `2pu9_A` +0.374 (full-trajectory Spearman; bootstrap CIs exclude zero).
- Token-adjusted partial correlations after nine rarity/instability metrics: +0.274 (DHFR), +0.220 (RNase), +0.248 (`2pu9_A`); CIs exclude zero. Token coupling attenuates RNase/2pu9 but does not eliminate convergence.
- All 51 protein×window residual correlations are positive; window-overall ρ +0.195 (DHFR), +0.286 (RNase), +0.234 (`2pu9_A`).
- Not a mechanism or Tier 2, and not a pure token-independent physical quantity. rDET→BW same-encoder association is partly circular and not used as confirmation.

### Agreement questions/actions
1. Shared residual physical origin beyond RMSF/χ1/RSA/raw φψ: collective loop/interface motions vs representation-specific components.
2. External NMR S²/HDX/functional labels; held-out non-homologous panel after masking tags and family grouping; incremental value over conventional and single-model scores.
3. Consensus use for simulation QC and perturbation triage; compare consensus against model-specific scores.
4. Corrected raw top C: DHFR Gly121/Ala143/Asp122/Glu120/Thr123/His149/Tyr111/Asp142; token-adjusted top Ala143/Gly121/Thr123/Arg158/Pro25/Tyr111. RNase raw top Asp14/Gln101/Asn24/Gln28/Val118/Ser15/Ser16/His48. 2pu9 raw top Lys2/Glu77/Thr3/Cys78/His79/Ala6/Cys80/Leu4. In-sample Tier0 triage only.

## Direction B — DISAGREEMENT: backbone–microenvironment decoupling (Tier 0 exploratory)
Signed `D=ENS_resid_z−SLAE_resid_z`; positive ENS-dominant. Four descriptive states: shared-high, ENS-dominant, SLAE-dominant, shared-low. Cutoffs descriptive.

### B1. ENS-selective high / SLAE low: backbone/packing geometry with quiet sidechains?
- Corrected counts: pooled both-high20, ENS-only18, SLAE-only19, other336 (393 residues).
- Corrected raw sidechain-heavy RMSF means: ENS-only1.284 Å < other1.402 < both-high1.605 < SLAE-only1.643 Å; sidechain−Cα pattern similar. Direction pooled but weak and **2pu9 reverses slightly** (ENS-only1.379 vs SLAE-only1.342); not universal.
- Corrected residual–raw sidechain RMSF correlation: SLAE residual +0.172; ENS residual +0.017. Old stronger values are superseded.
- ENS-only corrected membership is mixed rather than uniformly buried: DHFR Ile5/Ile94/Val78 are buried core examples, but `2pu9_A` Arg75/Glu74 and RNase Ser32/Ala52 are exposed, and RNase His12 is catalytic-region. Group-mean L0 half-set agreement is highest in ENS-only (0.800 vs 0.712 other), so on average these are not token-flip residues. Physical origin remains open (backbone/packing geometry vs representation-specific sensitivity).

### B2. SLAE-selective high / ENS low: backbone-silent sidechain/chemical plasticity?
- Corrected χ1 circular variance (per-residue time-series from `conventional_covariates/*.csv`, residues with χ1): ENS-only 0.169, SLAE-only 0.179, both-high 0.257, other 0.195. SLAE-only is **not** elevated relative to ENS-only or other; both-high has the widest χ1 amplitude. The earlier claim that SLAE-only shows higher χ1/χ2/χ3 width is withdrawn: the interim grouped χ1/χ2 circular-variance numbers (not reproduced here) are not produced by the corrected χ1 covariates.
- **Corrected χ2/χ3 amplitude/occupancy re-audit (2027-01-01, `audit_sidechain_torsions.py`):** recomputed from raw ATLAS trajectories on identical P100 frames; positive control χ1 matches corrected `conventional_covariates` per replica to max abs diff 4.77e-7. Circular-variance means (n with angle): χ2 ENS-only 0.311 (13), SLAE-only 0.440 (15), both-high 0.444 (12), other 0.317 (207); χ3 ENS-only 0.470 (4), SLAE-only 0.722 (9), both-high 0.590 (5), other 0.585 (80). Normalized rotamer occupancy entropy means: χ2 0.464/0.610/0.637/0.485 and χ3 0.586/0.859/0.792/0.749 in the same group order; dominant occupancy shows the inverse. Pooled, SLAE-only therefore has wider and more evenly occupied χ2/χ3 distributions than ENS-only/other, which is the only surviving raw-torsion support for side-chain width/occupancy. It is **weak, uncertain and heterogeneous**: 95% bootstrap CIs for SLAE-only minus ENS-only and minus other include zero for χ2 and χ3 amplitude (χ3 entropy SLAE−ENS CI barely excludes zero with n=9 vs 4); both-high is equally high for χ2; per protein DHFR reverses for χ2 (ENS 0.432 > SLAE 0.382) and RNase drives the pooled elevation. These raw torsions largely track conventional sidechain mobility/exposure (χ2 amplitude ρ +0.549 with raw sidechain RMSF, +0.425 with RSA) and correlate weakly with model residuals (χ2 ENS resid −0.021, SLAE resid +0.141; χ3 −0.176/+0.063). Tier 0 descriptive only; see `sidechain_torsion_audit.md`/`.json`.
- Rotamer **transition rate** still does not explain residual: χ1 flips similar ENS-only≈0.470 vs SLAE-only≈0.464 /ns; rates vs residuals near zero/noisy. With corrected χ1 amplitude not separating the groups either, neither χ1 width nor χ1 switching frequency explains SLAE-only; the modest corrected χ2/χ3 width/occupancy signal, side-chain displacement (pooled raw sidechain RMSF), hydrogen-bond/contact reorganization remain candidates requiring matched controls.
- Secondary-structure switching not general explanation: DSSP transitions rare; ENS-only median≈0.0067/ns vs SLAE-only≈0.0133, both-high median0. Only outliers DHFR Ile94/Asp131, RNase His12, 2pu9 Arg75 have high transition rates.
- Directional test: higher-order backbone geometry for ENS-only; side-chain occupancy/χ2–χ3 state widths, transient H bonds/contacts for SLAE-only. Corrected χ1/χ2/χ3 amplitude and occupancy done (above); matched controls and systematic H-bond/contact group tests remain. H-bond lifetimes detailed only for DHFR top residues so far.

### B3. Temporal disagreement
- Corrected per-window mean|D_t|≈0.979 DHFR,0.954 RNase,0.945 2pu9; ≈40% observations |D_t|>1. Persistent ENS-dominant counts53/52/44; persistent SLAE-dominant60/48/46; intermittent72/47/41.
- DHFR corrected handoffs: Gly121 SLAE-dominant14/17 windows (strong early, meanD−1.41); Glu120 switches early SLAE-dominant to sustained ENS-dominant from window9 (D_t up to+2.60); Asn23/Leu24/Asn37/His124 also shift. Non-overlapping-window sensitivity (5 coarse windows) preserves these qualitatively. Exploratory lead-lag cross-correlation on overlapping 5 ns windows gave descriptive ENS→SLAE lead in Met20-end/C-term, no clear lead in FG; not universal SLAE-first and not proof of priming. Tier0 descriptive only; needs formal non-overlap lag uncertainty/raw state ordering/independent MD.

## Evidence guardrails
Agreement Tier1 only measurement candidate; DHFR timing/2pu9 function still Tier0. Disagreement groups post hoc with three discovery proteins, no external labels. Both models read same trajectories. Raw dynamics/observables are conventional context, not mechanism. Old pre-correction numbers superseded.

## Canonical files
`results/slae_panel/cross_model_partial_token_controls.json`, `ensembits_token_nuisance_check.json`, `cross_model_disagreement_per_residue.csv`, `_summary.json`, `cross_model_temporal_disagreement_per_residue.csv`, `_summary.json`, `raw_sidechain_mobility.csv`, `raw_sidechain_rotamer_chi123.csv`, `raw_rotamer_transition_rates.csv`, `raw_dssp_transition_rates.csv`, `dhfr_top_raw_hbond_contact.json`, `dhfr_top_hbond_distance_lifetimes_all_reps.csv`.
