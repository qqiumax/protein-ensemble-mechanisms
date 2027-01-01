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

## 4. Open / not yet done

- Independent DHFR MD completion and frozen test; six seeds only two cohorts, need≥18 same-condition or more conditions for formal Holm power; second structure1RX7+CHARMM36 built but not run.
- Hydrogen-bond/DSSP **lifetimes** full cross-replica: preliminary R1 distance-proxy lifetimes computed; R2/R3 columns in this pilot were duplicated R1 due cache bug and are invalid. Must rerun properly before citing occupancy/lifetime replication.
- Non-overlapping/lagged cross-correlation lead–lag; predictive future local rearrangement models; external NMR S²/HDX/allosteric validation; full SLAE training-set overlap/homolog mapping.
- Pending report prose cleanup to corrected values.

## 5. What next, in order

1. Fix and rerun Hbond lifetime per replica; transient contacts; integrate lifetimes with rotamer state dwell/occupancy. Current physical picture: residual reflects conformational amplitude/occupancy more than switch frequency; chemical specificity remains hypothesis.
2. Temporal non-overlapping lead–lag + raw state ordering; independent trajectories for any precedence claim.
3. Agreement common score: held-out panel after masking tags and family splitting; external NMR/HDX/functional labels incremental value.
4. Disagreement: match ENS-only/SLAE-only to controls on residue type/RSA/RMSF; raw higher-order backbone geometry and side-chain occupancy/χ3; explain complementarity vs model artifacts.
5. Simulation QC apo/holo missing cofactor use case.
6. Do not start new big MD until frozen DHFR validation and physical observables above are properly analyzed.
