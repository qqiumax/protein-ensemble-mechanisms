# Status report — what we did, what survived, what was rejected, what next

Date: 2027-01-01 (post χ1-correction). This supersedes pre-correction numeric summaries. Note: goal's "Tier 1 candidate" is project-defined measurement-level candidate status, not biological mechanism proof.

## 1. What we did

- S4: verified/extracted ATLAS DHFR 3dau_A, RNase A 7rsa_A, FTR catalytic chain 2pu9_A; computed ENSEMBITS tokens and continuous latents, conventional covariates, SLAE embeddings for all three (R1–R3), raw geometry/rotamer/contact/DSSP audits, metadata/homology audits and partial pretraining-ID audit.
- S5: continuous latent divergence (`BW_z`) and residual after RMSF/χ1/RSA; per-window 20 ns analyses; SLAE×ENSEMBITS residual convergence; token-instability controls; raw χ1/χ2/χ3, sidechain RMSF, DSSP, contact/H-bond audits; DHFR time waves and RNase/2pu9 regime comparisons.
- Found and fixed a χ1 axis bug; rebuilt reliable core results. Frozen DHFR prediction remains unchanged. Independent E. coli DHFR CUDA MD is running separately (one worker; six seeds queued).

## 2. Conclusions that currently stand

### A. Supported: continuous ENSEMBITS latent residual is a measurement-level Tier 1 candidate

After correction, full-trajectory SLAE angular residual vs ENSEMBITS continuous residual Spearman:

| Protein | ρ | bootstrap 95% CI | token-adjusted partial ρ | 95% CI |
|---|---:|---:|---:|---:|
| DHFR | +0.274 | 0.126–0.407 | +0.274 | 0.135–0.416 |
| RNase A | +0.390 | 0.233–0.531 | +0.220 | 0.048–0.379 |
| 2pu9_A | +0.374 | 0.185–0.532 | +0.248 | 0.067–0.409 |

Window-overall residual ρ +0.195/+0.286/+0.234; all 51 protein×window correlations positive. Not simple RMSF/χ1/RSA or coarse raw φψ variance; token-adjusted positive across three non-homologous enzymes. This is the strongest robust result. **Not mechanism/Tier2.**

### B. DHFR discovery time envelopes survive correction as Tier 0 lead

Corrected region residual-z: Met20-end22–26 rises early/mid to≈+2.65 then declines; FG-core119–123 turns positive mid, peaks≈+2.52 late; C-term142–150 remains elevated≈+1.7–1.9. Coherent with raw contact/φψ in the same discovery trajectories, but frozen independent MD validation is not yet possible (seed20271101 unfinished).

### C. DHFR corrected consensus top shifts to FG/C-terminal loop/contact region

Raw C top: Gly121, Ala143, Asp122, Glu120, Thr123, His149, Tyr111, Asp142. Token-adjusted top: Ala143, Gly121, Thr123, Arg158, Pro25, Tyr111. This prioritization is in-sample Tier0, not validated functional sites.

### D. Raw DHFR top-residue networks provide concrete perturbation hypotheses

- Gly121: backbone H bond/proximity to Val119, packing Val13/Val16/Thr15/Thr123; no sidechain.
- Ala143: backbone H bonds Asp142/His149/Ser150; contacts Leu141, Ala147–Ser151; no sidechain rotamer.
- Thr123: N-term12–16 backbone H bonds, OG1–Asp122 interaction, links Gly121/His124/His125.
- Arg158: rich H-bond/salt-bridge network to 104–108, Glu129, Asp132, Arg159; χ2/χ3 plasticity.
- Glu120: high χ3/sidechain plasticity and temporal SLAE→ENS handoff, but no persistent H bond at≥5%; transient candidate.
- His149: C-term↔Met20-end/β-sheet packing contacts; fewer stable H bonds.

### E. Agreement/disagreement is structured but modest

Corrected descriptive groups: both-high20, ENS-only18, SLAE-only19, other336. Raw sidechain RMSF means ENS-only1.284, other1.402, SLAE-only1.643, both-high1.605; direction exists pooled but 2pu9 reverses slightly, so not universal/strong. Temporal disagreement persists qualitatively (mean|D_t|≈0.95–0.98; many persistent and intermittent residues; DHFR Gly121 early SLAE-dominant, Glu120 switches SLAE→ENS). Tier0.

### F. Matched-control reanalysis: raw group signatures largely conventional (Tier 0 exploratory)

Script `05-analysis/scripts/matched_control_reanalysis.py`; outputs `matched_control_reanalysis.md`/`.json`. Corrected table only; in-sample three proteins; no multiple-testing correction. Unadjusted raw differences vs `other` are modest and within-protein permutation p all >0.15. Adjusted OLS (HC3, protein+residue-type fixed effects + other raw covariates): ENS-only raw sidechain RMSF −0.068 Å [95% CI −0.161,+0.026] p=.156, RSA +0.065 [−0.016,+0.147] p=.117, CA RMSF +0.019 [−0.049,+0.087] p=.580; nearest matched ENS-only sidechain RMSF +0.028 [−0.093,+0.160] — the raw "quiet sidechains" signature is **not robust**. SLAE-only raw sidechain RMSF direction is estimator-dependent: nearest matched +0.311 Å [+0.068,+0.602], all same-type/same-protein controls +0.204 [−0.074,+0.557], OLS adjusted +0.122 [−0.026,+0.270] p=.105; RSA excess collapses (+0.001 adjusted); CA RMSF adjusted −0.124 [−0.234,−0.014] p=.028 conditionally negative while unadjusted null. SLAE-only is nominally enriched for charged residues (9/19=47.4% vs other 77/336=22.9%, Fisher OR 3.03 p=.0249, within-protein permutation p=.0262, uncorrected small n); ENS-only 5/18=27.8% not enriched. All six terminal residues are `other`; no selective residue is terminal.

**Torsion outcomes:** sequential OLS SLAE-only χ2 amplitude coefficient +0.120 (protein only) → +0.102 after residue type → +0.092 after RSA+CA → +0.043 [−0.035,+0.121] p=.280 after adding raw sidechain RMSF; χ2 entropy +0.122→+0.094→+0.086→+0.033 [−0.060,+0.126]; χ3 amplitude +0.030 [−0.164,+0.223] and entropy +0.051 [−0.081,+0.183] already null after residue-type adjustment. Nearest controls still show higher SLAE-only χ2 amplitude/entropy (+0.162 [+0.051,+0.278]; +0.169 [+0.053,+0.292]) but targets remain ≈0.23 Å more mobile than matched controls, so this does not demonstrate a difference beyond conventional mobility. **Verdict:** weak pooled χ2/χ3 longer-torsion signal is not established beyond residue type/protein/exposure/backbone mobility/χ1; at most a candidate for prospective matched/perturbation tests. ENS-only raw-coordinate separation weak/not robust; higher-order backbone geometry remains untested. Tier 0 only.

## 3. Questions/claims rejected, not supported, or downgraded

| Claim / shortlist question | Verdict | Evidence |
|---|---|---|
| Strict discrete rDET is robust main signal | **Rejected/downgraded** | sparse: DHFR1/159, RNase15/124,2pu99/110; rDET↔BW partly same-encoder circular |
| BW merely local RMSF/χ1/RSA or raw φψ variance | **Rejected as complete explanation** | residual cross-model convergence; raw φψ variance weak/negative; token adjusted still positive |
| High BW automatically functional/novel mechanism | **Rejected** | RNase global drift tracks raw RMSD≈.97/globalφψ≈.80; simulation relaxation possible |
| 2pu9 high cluster proves native redox/FeS dynamics | **Rejected/downgraded** | protein-only free CYS, no FeS, Cys50–Cys80 SG>3Å all frames; R3 cluster collapse artifact alternative |
| Tokens alone explain all cross-model residual | **Rejected but qualifies** | token-adjusted partial still positive; RNase/2pu9 substantially attenuated |
| SLAE-only difference = higher generic rotamer transition rate | **Not supported** | χ1 flip rates similar ENS/SLAE; χ2/χ3 correlations near zero/noisy |
| ENS-only difference = secondary-structure switching | **Not supported broadly** | DSSP transitions rare; only few outliers (Ile94,Asp131,His12,Arg75); both-high median0 |
| SLAE-only uniformly higher raw sidechain mobility | **Weakened, not universal** | pooled direction but 2pu9 reverses; residual-sidechain ρ dropped to≈.17 |
| Rotation about χ1 alone captures SLAE plasticity | **Rejected as sufficient** | SLAE raw angular correlates RMSF/RSA; residual needs higher-order; χ2/χ3 and sidechain displacement more informative |
| ENS-only raw quiet-sidechain/RSA/CA signature is robust beyond controls | **Not robust/not established** | ENS-only raw sidechain RMSF matched +0.028 [−0.093,+0.160], adjusted −0.068 [−0.161,+0.026] p=.156; RSA/CA adjusted CIs cross zero; in-sample Tier0 |
| χ2/χ3 longer-torsion width/occupancy is a group-specific increment beyond conventional covariates | **Not established** | Matched χ2 amplitude/entropy higher (+0.162/+0.169) but controls remain ≈0.23 Å less mobile; adding raw sidechain RMSF to OLS makes SLAE-only χ2 amplitude +0.043 CI crosses zero; χ3 null after residue-type adjustment; Tier0 |
| SLAE-only charged-residue enrichment | **Nominal exploratory clue only** | 9/19=47.4% vs other77/336=22.9%, Fisher OR3.03 p=.0249, permutation p=.0262 uncorrected; small n; not mechanism |

## 4. Open / not yet done

- Independent DHFR MD completion and frozen test. Seed `20271101` is still running (67.89 ns / 100 ns at 2027-01-01 23:23:24 +08:00, `done.json` absent); the six queued seeds give at most two three-replica cohorts, while formal frozen sign-flip/Holm significance requires ≥18 same-condition trajectories (6 cohorts) all positive or more conditions. Second condition `1RX7`+CHARMM36 is prepared/built but not launched. No partial trajectory enters the frozen test.
- Hydrogen-bond/DSSP dynamics: corrected all-replica donor–acceptor-distance lifetimes are saved in `05-analysis/results/slae_panel/dhfr_top_hbond_distance_lifetimes_all_reps.csv` (R1/R2/R3 distinct). They are **distance proxies (≤3.5 Å), not angle-resolved H-bond lifetimes**, and cover only DHFR top-residue contacts—not a systematic group-wide test. DSSP secondary-structure transition rates are computed (rare; not a broad explanation of ENS-only).
- Corrected raw torsional amplitude/occupancy re-audit completed (`audit_sidechain_torsions.py`, P100 raw ATLAS R1–R3, χ1 positive control matches corrected covariates to 4.77e-7): χ1 circular variance ENS-only 0.169, SLAE-only 0.179, both-high 0.257, other 0.195 (not elevated in SLAE-only). Corrected χ2 circular variance ENS-only 0.311 (n=13), SLAE-only 0.440 (15), both-high 0.444 (12), other 0.317 (207); χ3 0.470 (4), 0.722 (9), 0.590 (5), 0.585 (80). Normalized occupancy entropy χ2 0.464/0.610/0.637/0.485; χ3 0.586/0.859/0.792/0.749 (same group order). Pooled SLAE-only has wider/more evenly occupied χ2/χ3 than ENS-only/other, but CIs for amplitude differences include zero, both-high is equally high for χ2, DHFR reverses for χ2 and RNase drives elevation, χ3 n tiny, and raw torsions track sidechain mobility/exposure more than model residuals. Matched-control/covariate-adjusted reanalysis (section F) largely explains this by conventional raw sidechain mobility/exposure/residue type; not established beyond controls. Tier 0 descriptive only; canonical files overwritten (`sidechain_torsion_audit.md`/`.json`, `matched_control_reanalysis.md`/`.json`).
- Temporal: non-overlapping-window sensitivity and an exploratory DHFR lag cross-correlation are done (Tier 0, overlapping 5 ns windows, 3 discovery trajectories). A formal non-overlap lag estimate with uncertainty, raw side-chain→backbone state ordering, predictive future local rearrangement models and independent-trajectory replication remain open.
- External NMR S²/HDX/functional-label coverage and benchmarking not started; full SLAE training-set overlap/homolog mapping pending.
- Report prose cleanup completed: current reports/memos/shortlist overwritten with corrected canonical values; superseded numbers remain only in git history and append-only historical logs.

## 5. What next, in order

1. Agreement (Tier 1 measurement-level candidate): freeze score definitions, then external label/coverage check and held-out non-homologous panel with incremental value over RMSF/RSA/single-model scores.
2. Disagreement (Tier 0, narrowed): matched-control reanalysis completed and weakens raw signature claims (section F). Next: higher-order backbone collective geometry plus artifact/sensitivity checks for ENS-selective; systematic H-bond/contact reorganization and packing tests for SLAE-selective; if revisiting torsions, design prospective matched/perturbation tests rather than more in-sample subgroup contrasts. Do not use a single consensus as the only readout.
3. Temporal (Tier 0 descriptive only): formal non-overlap lag with uncertainty and raw state ordering; independent trajectories (completed DHFR seeds) for any precedence claim. Current exploratory DHFR lag suggests ENS→SLAE in Met20-end/C-term, not universal SLAE-first priming.
4. Frozen DHFR validation: when a complete cohort of three independent seeds with `done.json` status ok exists, run `run_frozen_dhfr_validation.py` once; keep collecting the six queued seeds for two cohorts (descriptive only unless ≥6 cohorts all positive or more conditions). Decide separately whether to launch prepared `1RX7`+CHARMM36 condition. Do not start other new big MD before this.
5. Simulation QC apo/holo/cofactor-state use case as applied direction, not primary biological novelty.
6. If extending torsions beyond χ1–χ3, use the corrected `audit_sidechain_torsions.py` conventions; do not cite the withdrawn χ1-width claim or pre-fix values from git history as current.
