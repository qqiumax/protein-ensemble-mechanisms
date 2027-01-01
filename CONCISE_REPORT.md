# Protein Ensemble Mechanisms — Concise Corrected Report

**Date:** 2027-01-01 (after χ1 axis-bug correction). **Status:** interim, exploratory, not peer reviewed. No result is Tier 2 or proves a biological mechanism. “Tier 1 candidate” is the project's measurement-level candidate status.

## What was done

- ATLAS v2 backbone/continuous analyses for DHFR (`3dau_A`), RNase A (`7rsa_A`), FTR catalytic chain (`2pu9_A`); ENSEMBITS tokens and pre-quantization latents; conventional covariates; SLAE embeddings for all three enzymes (R1–R3); raw φ/ψ, χ1–χ3, sidechain RMSF, DSSP, contacts, hydrogen-bond occupancy in DHFR; homology/construct audits; partial pretraining-ID audit.
- A χ1 circular-variance axis bug was fixed. Corrected outputs overwrite canonical filenames; old pre-correction numerical outputs must not be cited. Independent E. coli DHFR CUDA MD is running separately.

## Conclusions that stand

### 1. Measurement-level Tier 1 candidate: continuous ENSEMBITS latent residual converges with SLAE plasticity

| Protein | Full-trajectory Spearman (bootstrap 95% CI) | Token-adjusted partial ρ (95% CI) | Window overall ρ | Positive windows |
|---|---:|---:|---:|---:|
| DHFR | +0.274 (0.126–0.407) | +0.274 (0.135–0.416) | +0.195 | 17/17 |
| RNase A | +0.390 (0.233–0.531) | +0.220 (0.048–0.379) | +0.286 | 17/17 |
| 2pu9_A | +0.374 (0.185–0.532) | +0.248 (0.067–0.409) | +0.234 | 17/17 |

Both models are independently pretrained, but read the same trajectories. RNase/2pu9 residuals partly track same-encoder token rarity/instability (L0 rarity vs ENS residual +0.541/+0.373; DHFR weak +0.030); token-adjusted partial correlations remain positive. Continuous residual is not simply local RMSF/χ1/RSA or raw φψ circular variance. This is a moderate measurement-level candidate, not mechanism.

### 2. DHFR discovery temporal envelopes remain a Tier 0 lead after correction

Corrected region residual-z: Met20-end22–26 rises to ≈+2.65 early/mid then declines; FG-core119–123 peaks ≈+2.52 late and stays high; C-term142–150 remains elevated ≈+1.7–1.9. They aligned with same-discovery raw inter-loop contact and φψ changes, but independent newly generated MD has not yet completed, so this is not validated.

### 3. Corrected DHFR consensus top shifts to FG/C-terminal contact loops

Raw C top: Gly121, Ala143, Asp122, Glu120, Thr123, His149, Tyr111, Asp142. Token-adjusted top: Ala143, Gly121, Thr123, Arg158, Pro25, Tyr111. In-sample Tier 0 triage, not validated functional sites.

### 4. Raw DHFR networks yield concrete perturbation hypotheses

- **Gly121:** no sidechain; backbone contact/H bond to Val119, packing Val13/Val16/Thr15/Thr123. Backbone/packing geometry node.
- **Ala143:** no sidechain rotamer; backbone H bonds Asp142/His149/Ser150; contacts Leu141, Ala147–Ser151.
- **Thr123:** N-terminal12–16 backbone H bonds; OG1–Asp122 dynamic H bond; links Gly121/His124/His125.
- **Arg158:** multivalent H-bond/salt-bridge hub involving residues104–108, Glu129, Asp132, Arg159; χ2/χ3 plastic.
- **Glu120:** high χ3/sidechain mobility and suggestive SLAE→ENS temporal handoff; no persistent H bond at ≥5%, transient candidate.
- **His149:** C-term↔Met20-end/β-sheet packing contacts; lower persistent-H-bond counts.

All-distances proxy lifetimes (donor–acceptor ≤3.5 Å, not full angle-resolved H-bond lifetimes) were computed for R1–R3. Thr123 backbone Ile14 N→O occupancy≈96.8%, longest continuous run≈22.9 ns; Arg158 N→Gln108 O≈94.1%; Arg158 sidechain–Ala107/Leu104 contacts are faster, mean runs≈0.43/0.16 ns; Gly121–Val119 flickers rapidly (mean≈0.032 ns, occupancy≈39%).

### 5. Agreement/disagreement structured but moderate, Tier 0

Corrected groups: both-high20, ENS-only18, SLAE-only19, other336. Raw sidechain RMSF means ENS-only1.284<other1.402<SLAE-only1.643, both-high1.605 Å; direction pooled but 2pu9 reverses slightly. Temporal disagreement mean|D_t|≈0.95–0.98, many persistent/intermittent residues; DHFR Gly121 SLAE-dominant early14/17 windows, Glu120 switches SLAE→ENS from window9. These are hypothesis-generating.

**Matched-control reanalysis (Tier 0 exploratory; `matched_control_reanalysis.md`/`.json`).** Raw signatures are largely conventional: within-protein permutation p all >0.15; ENS-only raw quiet-sidechain signature disappears after controls (nearest matched +0.028 Å [−0.093,+0.160]; adjusted OLS −0.068 [−0.161,+0.026] p=.156); SLAE-only raw sidechain RMSF direction is estimator-dependent (matched +0.311 [+0.068,+0.602]; all same-type +0.204 [−0.074,+0.557]; adjusted +0.122 [−0.026,+0.270] p=.105). SLAE-only is nominally enriched for charged residues (9/19=47.4% vs other 77/336=22.9%, Fisher OR3.03 p=.0249, within-protein permutation p=.0262; uncorrected, small n). All six terminal residues are other; no selective residue terminal. For corrected χ2 amplitude, SLAE-only sequential OLS is +0.120 protein-only, +0.102 after residue type, +0.092 after RSA+CA, but drops to +0.043 [−0.035,+0.121] p=.280 after raw sidechain RMSF; χ2 entropy +0.033 [−0.060,+0.126]; χ3 null after residue-type adjustment. Nearest controls still show higher SLAE-only χ2 amplitude/entropy (+0.162/+0.169, CIs exclude 0) but remain ≈0.23 Å less mobile than targets, so do not establish an increment beyond conventional mobility. Verdict: weak pooled χ2/χ3 longer-torsion signal is not established beyond residue type/protein/exposure/backbone mobility/χ1; at most prospective-test candidate.

**Systematic raw H-bond/polar/packing contact profiles (round 3, Tier 0 exploratory; `hbond_contact_group_summary.md`/`.json`).** Heavy-atom P100 distance proxies over all 393 residues; positive QC reproduces earlier DHFR pair occupancies (Ile14 N→Thr123 O 0.963 vs 0.968; Arg158 N→Gln108 O 0.950 vs 0.941; Gly121 N→Val119 O 0.370 vs 0.392). **Round-3 initial ENS-only candidate (withdrawn in round 4 as alpha-helix-confounded, see next paragraph):** backbone N(non-PRO)–O proxy degree (≤3.5 Å, |i−j|≥2) means ENS-only 1.994 (n=18), SLAE-only 1.425 (19), both-high 1.242 (20), other 1.729 (336). Raw unadjusted ENS-only vs other +0.265 [−0.086,+0.624], within-protein permutation p=.335 (not significant); covariate-adjusted OLS +0.429 [+0.024,+0.834] p=.038 (n=377; +0.428 [+0.025,+0.830] p=.037 without sidechain mobility n=393); matched same-protein exact-type controls on RSA+Cα RMSF +0.877 [+0.327,+1.394], 13/18 pairs positive, per-protein +0.580 DHFR/+1.693 RNase/+0.249 2pu9; all same-type controls +0.508 [+0.042,+0.949]. One of many metrics, small n, controls do not capture secondary structure → hypothesis: ENS-only residues may be unusually embedded in backbone N–O coordination for their type/exposure/flexibility, not mechanism. Both-high donor occupancy adjusted lower −0.223 [−0.384,−0.062] p=.007. SLAE-only no backbone excess. Side-chain polar partner count raw ENS-only 0.825 (n=9), SLAE-only 0.648 (15), both-high 1.030 (14), other 0.838 (174); adjusted SLAE-only −0.054 [−0.341,+0.232] p=.711, matched −0.349 [−0.719,+0.042]; no positive support for SLAE-only enhanced polar/H-bond network (proxy ignores direction/angles). Packing partners raw SLAE-only fewer (1.857 vs other 2.784; diff −0.926 [−1.480,−0.305], perm p=.043; persistent 1.741 vs2.870, p=.026) but adjusted coefficients collapse (count +0.010 [−0.302,+0.323], persistent −0.087 [−0.522,+0.347]) because packing tracks RSA (−0.877)/mobility; raw deficit reflects exposed/flexible residues, not group-specific packing. Raw contact proxies correlate weakly with model residuals. Tier 0 only.

**Round-4 higher-order geometry / DSSP follow-up WITHDRAWS the ENS-only backbone-coordination lead as independent (`backbone_geometry_collective_summary.md`/`.json`).** ENS-only is strongly alpha-helix-rich: DSSP mean helix occupancy ENS-only 0.652 (median0.952) vs SLAE-only0.213/both-high0.225/other0.283 (unadjusted diff +0.369 [+0.155,+0.574], within-protein permutation p<0.0001); coil occupancy 0.218/0.565/0.677/0.450. Backbone N–O proxy degree correlates with helix occupancy ρ=+0.666 and coil −0.595. Adding helix+strand occupancy to the round-3 adjusted OLS model flips ENS-only coefficient from +0.429 [+0.024,+0.834] p=.038 to −0.269 [−0.679,+0.140] p=.197 (R² .341→.681; helix coeff +1.873 [1.642,2.105] per occupancy). So the positive adjusted/matched backbone proxy result is explained by alpha-helix secondary-structure embedding, not higher-order coordination beyond conventional structure. Higher-order collective Cα PCA top10 (300 P100 frames R1–R3 per protein, SVD) shows no positive ENS-only/SLAE-only excess after adjustment: top10 variance fraction ENS +0.011 [−0.029,+0.050] p=.597, SLAE −0.031 [−0.083,+0.022] p=.250, both +0.018 p=.541; top10 collective RMS ENS +0.048 [−0.006,+0.103] p=.080, SLAE −0.020 p=.530; total Cα variance differences vanish adjusted; matched CIs include0. Isolated SLAE-only lower PC1 variance fraction −0.046 [−0.092,−0.001] p=.047 uncorrected among many metrics is nominal only, not interpreted. DSSP occupancy and collective Cα metrics correlate weakly with model residuals (helix vs ENS/SLAE resid −0.005/−0.012; top10 fraction −0.024/−0.043). Alternative-checkpoint/shuffled-encoder ablation not feasible: only single reported ENSEMBITS checkpoint available, no retraining performed; helix-specific encoder sensitivity remains untested alternative explanation for helix-rich ENS-only membership, not mechanism. Tier 0 exploratory, small n, no multiplicity correction.

## Rejected / downgraded / not supported

- Strict discrete rDET as robust main signal: sparse and partly circular with continuous latent; auxiliary only.
- Continuous signal explained only by RMSF/χ1/RSA/raw φψ: rejected; not fully explained.
- High BW automatically functional/novel mechanism: rejected; RNase global drift follows raw RMSD/globalφψ and can be relaxation.
- 2pu9 active cluster proves native redox/FeS mechanism: downgraded; protein-only free thiols, no FeS/disulfide geometry, R3 cluster collapse artifact alternative.
- Rotamer transition rate explains SLAE-selective residual: not supported (χ1 flip rates similar; correlations near zero/noisy).
- Elevated χ1 circular-variance amplitude explains SLAE-selective residual: not supported after correction (means ENS-only 0.169, SLAE-only 0.179, both-high 0.257, other 0.195). Corrected raw χ2/χ3 amplitude/occupancy re-audit gives only weak pooled descriptive support for wider/more evenly occupied longer torsions in SLAE-only: χ2 circular variance 0.440 vs ENS-only 0.311 / other 0.317 (both-high also 0.444; n=15/13/207/12), χ3 0.722 vs 0.470 / 0.585 (n=9/4/80); occupancy entropy χ2 0.610 vs 0.464/0.485/0.637 (both-high), χ3 0.859 vs 0.586/0.749/0.792. Amplitude difference bootstrap CIs include zero, DHFR reverses for χ2 (ENS 0.432>SLAE 0.382), RNase drives pooled elevation, χ3 n tiny, and correlations with model residuals are weak (χ2 ρ ENS −0.021 / SLAE +0.141; χ3 −0.176/+0.063) while tracking raw sidechain RMSF/RSA. Matched-control/covariate-adjusted reanalysis largely explains this by conventional raw sidechain mobility/exposure/residue type; not established beyond controls.
- ENS-only raw quiet-sidechain/RSA/CA signature robust beyond controls: not robust/not established (matched sidechain RMSF +0.028 [−0.093,+0.160]; adjusted −0.068 [−0.161,+0.026] p=.156).
- ENS-only backbone N–O coordination degree as an independent higher-order signature beyond conventional structure: withdrawn/downgraded in round 4—explained by alpha-helix enrichment (DSSP helix occupancy .652 vs .283; adding helix+strand occupancy flips OLS coefficient +.429 p=.038 → −.269 [−.679,+.140] p=.197).
- Longer-torsion width/occupancy is a group-specific increment beyond conventional covariates: not established (sequential OLS attenuation after raw sidechain RMSF; matched χ2 positive but incomplete mobility balance; χ3 null after residue type).
- DSSP secondary-structure switching explains ENS-selective residual broadly: not supported; only few outliers (Ile94,Asp131,His12,Arg75); both-high median transitions0.
- SLAE-only uniformly higher raw sidechain mobility: weakened, not universal per protein.
- χ1 alone sufficient for SLAE plasticity: rejected; sidechain displacement direction is estimator-dependent and corrected χ2/χ3 width/occupancy differences are not established beyond conventional covariates (Tier 0 descriptive only).

## Not yet done / next

1. Complete independent DHFR MD and frozen validation; seed20271101 was at 70.02 ns/100 ns on 2027-01-01 23:39:51 +08:00 (running). Six queued seeds give only two cohorts; formal frozen Holm power requires ≥6 cohorts all positive; second structure1RX7+CHARMM36 prepared but not run. No partial trajectory enters the frozen test.
2. Temporal non-overlapping-window sensitivity (5 coarse windows) preserves the qualitative disagreement/handoff picture; an exploratory overlapping-window DHFR lag analysis shows descriptive ENS→SLAE lead in Met20-end/C-term and no clear lead in FG. Both remain Tier 0 descriptive: neither proves SLAE-first priming or a universal temporal-wave law. Formal non-overlap lag with uncertainty, raw state ordering, independent trajectories and predictive future local rearrangement (only after event validation) remain open.
3. External NMR S²/HDX coverage and functional/allosteric benchmarks; held-out panel after masking tags and family grouping — not yet started.
4. Side-chain transition-rate and DSSP results are raw dynamics context, not mechanism; corrected χ1 amplitude does not isolate SLAE-only; matched-control reanalysis shows corrected χ2/χ3 width/occupancy is largely explained by conventional raw sidechain mobility/exposure/residue type and not established as an increment (Tier 0; `matched_control_reanalysis.md`). Hydrogen-bond occupancies/lifetimes are donor–acceptor distance proxies (≤3.5 Å), not angle-resolved rates, and cover only DHFR top residues.

Canonical corrected outputs are in `05-analysis/results/slae_panel/` with no `_corrected` duplicates. Full Chinese status: `REPORT.md`/`05-analysis/STATUS_REPORT.md`.
