# Methods skeleton + claim–evidence map (internal companion to the Results/Discussion narrative draft)

Date: 2027-01-02 (goal round 13). Internal research-writing artifact, **not submission-ready**: no new experiments, no new data, no literature search or citations drafted, no target journal chosen. Axes applied: `task=manuscript` (internal sections), `paper_type=research`, `section=method`, `language=en`, `journal=generic`. Uses only corrected canonical old data and existing scripts. The Results/Discussion draft is `05-analysis/nuance_results_discussion_draft.md`; the interpretation ledger is `05-analysis/nuance_interpretation.md` (N1–N10).

## 1. One-sentence argument

In three non-homologous enzyme MD ensembles read by two pretrained protein-ensemble representations, we find a moderate measurement-level convergence of continuous replica-heterogeneity residuals that mainly tracks continuous ENSEMBITS latent dispersion rather than discrete token flipping, while the orthogonal model-discordant axis is not explained by measured raw structural descriptors; the work establishes a structurally patterned representation-level signal, not a biological mechanism.

## 2. Terminology ledger (canonical forms locked for this draft)

| Canonical term | First-use definition | Variants seen / avoid | Decision |
|---|---|---|---|
| ENSEMBITS | pretrained ensemble tokenizer/latent representation | ENS, Ensembits, ENSEMBITS model | Use ENSEMBITS for model/representation; E for its residual score only |
| SLAE | all-atom chemical-environment autoencoder used for angular plasticity | SLAE model, slae | Use SLAE; A for its residual score only |
| E | ENSEMBITS continuous-latent replica-divergence residual z-score (`resid_z`) | ENS residual, ENS_z, resid_z | Use E=(ENS residual z); state `resid_z` only in code/provenance context |
| A | SLAE angular-plasticity residual z-score (`slae_angular_resid_z`) | SLAE residual z, angular resid | Use A |
| C | shared in-phase continuous score C=(E+A)/2 | consensus score, Cstd | Use C; call “shared C axis”, not “agreement phenotype” |
| D | discordant continuous contrast D=E−A; positive = ENS-dominant | D_calc, discordance score | Use D; call “discordant D axis”, not mechanism |
| BW_z | raw continuous ENSEMBITS latent replica divergence before residualization | BW, latent divergence | Use raw continuous BW_z; always distinguish from E residual |
| Token stability metrics | existing ENSEMBITS L0/L1/L2 half-set agreement and full-token divergence indicators | token nuisance, quantization artifact | Use “discrete-token stability metrics”; avoid calling them pure artifact |
| Four descriptive groups | ENS-only, SLAE-only, both-high, other defined by descriptive thresholds on E and A | subtypes, phenotypes, mechanisms | Use “threshold-tail groups/quadrants”, never biological classes |
| Tier 1 candidate | project-defined measurement-level candidate status | validated, mechanism | Keep internal; define before any external use |
| Tier 0 explanatory | exploratory descriptive old-data analysis below Tier 1 | proven, significant mechanism | Keep internal and explicit |

## 3. Methods skeleton (draft prose blocks; fill exact software/reference details later)

### 3.1 Data and ensembles

We reanalysed the corrected discovery set of three non-homologous enzymes: E. coli dihydrofolate reductase (DHFR, `3dau_A`, 159 residues, R1–R3), bovine pancreatic ribonuclease A (RNase A, `7rsa_A`, 124 residues) and Synechocystis ferredoxin–thioredoxin reductase catalytic chain (`2pu9_A`, 110 residues). For each protein, all-atom ATLAS v2 production trajectories of three replicas over 100 ns were read at P100 saved frames (one frame at each integer nanosecond 1–100 ns per replica; 300 frames per protein before any windowing). The 393 residues across the three proteins form the corrected residue-level analysis table (`cross_model_disagreement_with_chi123.csv`); all values reported here come from corrected canonical outputs after the χ1-covariate correction. No held-out panel or independent MD was used for the old-data analyses in this draft.

### 3.2 Representation-derived scores

ENSEMBITS was applied as a pretrained ensemble tokenizer/latent encoder; its continuous pre-quantization latent replica divergence was summarized as raw `BW_z`, and the ENSEMBITS continuous-latent residual E (`resid_z`) was obtained after residualizing on conventional covariates. SLAE was applied as a pretrained all-atom environment autoencoder; its angular-plasticity score was residualized on the corresponding conventional covariates to give A (`slae_angular_resid_z`). The definition D=ENS−SLAE is computed from corrected canonical columns and verified numerically (max absolute difference <1e-12 in `continuous_scores_nuance_audit.py`). For the continuous-axis follow-ups we defined C=(E+A)/2 and D=E−A. Both E and A are standardized within protein (mean 0, SD 1.000 per protein), so overall SDs are 0.997 each; C and D were standardized separately when used as regression outcomes. Exact layer names, checkpoint provenance, covariate lists and original residualization formulas remain those documented in `REPORT.md` and the corrected canonical scripts; no new checkpoint, retraining, alternative encoder ablation or external data was introduced.

### 3.3 Discrete token stability

Existing ENSEMBITS L0/L1/L2 token stability metrics from `05-analysis/results/panel_scan/<protein>_token_stability.csv` were merged by protein and residue. We used per-residue half-set agreement and full-token divergence indicators as discrete-token stability/instability summaries. These metrics and raw continuous BW_z are outputs of the same ENSEMBITS encoder; they were therefore treated as potentially overlapping readouts, never as independent external validation. Protein-specific token-block associations are reported separately.

### 3.4 Structural and raw chemical-environment descriptors

DSSP secondary-structure occupancies were computed over the same P100 frames and simplified into helix/strand/coil occupancy (`dssp_H_occ`, `dssp_E_occ` and derived dominant class at occupancy≥0.5). Raw conventional descriptors included median relative solvent accessibility, Cα root-mean-square fluctuation, raw side-chain heavy-atom RMSF, and the corrected χ1 circular variance; χ2/χ3 circular variances were available only for residues carrying those torsions. Existing old-data descriptor tables were reused without recomputation: collective Cα PCA variance fraction/RMS of the top modes, backbone N–O hydrogen-bond proxy degree (distance-only; no hydrogens, angles or protonation), side-chain polar-partner and heavy-atom packing-contact proxies, and the corrected χ1–χ3 rotamer audit outputs. Raw mobility/exposure ratios such as side-chain-RMSF/Cα-RMSF were derived deterministically from these canonical columns. These scalar proxies do not exhaust protein dynamics.

### 3.5 Statistical analyses (exploratory, old data)

Primary cross-representation association was Spearman rank correlation of E and A per protein, with residue-bootstrap confidence intervals and token-adjusted partial correlations as previously reported. Continuous C/D follow-ups used: Spearman correlations with raw descriptors; Kruskal–Wallis tests and between-class eta² for DSSP classes; Gaussian-rank tests via Spearman; OLS with protein fixed effects and HC3 covariance for descriptive conditional associations; in-sample R²/adjusted R²; and leave-one-protein-out (LOPO) cross-validated R² to detect overfitting across the three proteins. Token and raw-structure blocks were entered separately and jointly on top of raw BW_z in the round-10 follow-up. All new round-9–11 analyses are **Tier 0 exploratory in-sample explanatory**; they do not upgrade the underlying cross-model convergence above its project-defined Tier 1 measurement-level candidate status and involve no causal or mechanism claim. No multiplicity correction is claimed for exploratory descriptor scans; the D-axis analysis is framed as a bounded negative result, not as a search for positive subgroups. Temporal window analyses (17 overlapping 20 ns windows, 5 ns step; non-overlapping sensitivity) and frozen DHFR prediction validation rules are documented separately and are not altered here.

### 3.6 Software/reproducibility placeholders

[To complete before any manuscript: exact software versions, random seeds for residue bootstrap/permutation, retrieval dates, ATLAS release identifiers, checkpoint hashes, SLAE/ENSEMBITS architecture citations, and journal-specific reporting requirements.] Internal scripts and outputs: `05-analysis/scripts/continuous_scores_nuance_audit.py`, `token_continuous_mediation_audit.py`, `d_axis_raw_explainability_audit.py`, plus earlier core scripts listed in `REPORT.md`; outputs under `05-analysis/results/slae_panel/`.

## 4. Claim–evidence map (skill output format)

| Claim | Evidence | Status |
|---|---|---|
| Moderate cross-representation coupling of continuous residuals replicates across three enzymes at measurement level | E–A Spearman +.274/+.390/+.374; token-adjusted partial +.274/+.220/+.248 with CIs excluding 0; 51/51 protein×window positive; shared rank variance only 7.5–15.2% | **Supported as Tier 1 measurement-level candidate**; not mechanism, not independent experimental replication |
| Agreement and disagreement are orthogonal continuous coordinates | C=(E+A)/2 SD .824, D=E−A SD1.124; Pearson≈0 (algebraic given equal variances); E/A SD .997 | Supported descriptive/algebraic; four groups are threshold quadrants |
| ENS-only extremes are helix-rich and SLAE-only/both-high coil-rich, but continuous scores are linearly SS-neutral | Helix occupancy .652 vs .213/.225/.283; OR5.07 p=.0012; Kruskal p C .971/D .865; eta²≤.0003; adjusted continuous H_occ null | Supported descriptive structural composition; cause (representation bias vs physical modality) inferred/unresolved |
| Continuous latent residual is not reducible to discrete token flipping | Helical ENS-only high continuous ENS residual with token-stable point estimates (L0 agreement .833 vs .681; divergence .333 vs .463; CIs include0); generic token–residual coupling both models | Supported exploratory; precision limited (n=12) and token metrics noisy |
| Discrete token instability largely shadows raw continuous latent dispersion, not a large independent contaminant | L0div–BW_z ρ+.443; BW_z R² E .643/C .470/D .175/A .109; token block on BW_z adds in-sample +.019/ +.041/ +.029/ +.032 and LOPO +.014/−.012/−.005/+.014 for E/A/C/D; residual increments only RNase/2pu9 SLAE/C small | Supported explanatory Tier0; same-encoder, E built from BW_z, not independent physical validation |
| Shared C is dominated by continuous ENS latent dispersion with small token-shadow and raw mobility components | C–BW_z ρ+.583; C raw block R² .114 LOPO +.042; token shadow N9 | Supported explanatory Tier0; not pure physical signal |
| D is relatively token-independent and not explained by measured raw structural/chemical descriptors | D–L0div ρ+.088; token LOPO beyond BW_z +.014; max raw |ρ|≈.17; core raw block D R² .054 LOPO −.082; extended torsion n98 LOPO −.374 | Supported negative/bound Tier0; D's nature (representation noise vs unmeasured physical modality vs residualization) **needs evidence**, inferred/unresolved |
| Protein-specific mixtures differ (RNase/2pu9 stronger token-shadow than DHFR) | Token rarity vs E +.030 DHFR/+.541 RNase/+.373 2pu9; L0div–BW_z +.137/+.609/+.429; cross-protein LOPO | Supported descriptive heterogeneity; n=3 no universal law |
| DHFR temporal envelopes are a robust biological dynamic | Discovery region waves frozen as prediction; independent MD seed20271101 at ~73 ns/100 ns, done.json absent at drafting | **Needs evidence**; Tier0 only, not counted among stable conclusions |
| Any specific mechanism, function, allostery, causality or biomarker | None directly tested; raw selective-group signatures mostly conventional/estimator-dependent/withdrawn | Not supported; do not claim |

## 5. Assumptions, missing inputs, and guardrails

- **Target/venue unknown:** generic internal sections only; no journal formatting, word limit, authors, ethics/data-availability statements yet.
- **Literature positioning missing:** Introduction/References not drafted; no citations were invented in the narrative draft or here. Any future manuscript needs a separate verified literature search and reference verification.
- **Figures not made:** narrative draft lists five candidate figures/tables; current artifact is text only. No new plotting or image claims.
- **Independent validation pending:** DHFR frozen prediction not scored; six-seed power/future cohort plans remain as documented elsewhere. Do not mark complete or claim validation.
- **Internal tiers:** “Tier 1 candidate” is project-defined measurement-level status, not a community grading rubric; must be defined explicitly if used externally.
- **Available-checkpoint limitation:** only one ENSEMBITS checkpoint is available; no alternative/shuffled/undertrained ablation was fabricated. Encoder-specific sensitivity therefore remains unresolved.
- **No further in-sample feature stacking:** old-data interpretation is bounded; further raw feature combinations on the same 393 residues risk overfitting (LOPO negative). Next evidence should be new independent data, alternative representations/ablations, richer high-dimensional dynamical observables, or writing/figures based on established results.

## 6. Missing-work checklist before submission (not started)

1. Verified literature framing and citations for ENSEMBITS, SLAE, ensemble representations and protein dynamics context.
2. Exact Methods completion (software versions, parameters, checkpoint hashes, seeds, data accessions).
3. Decide whether this is a regular research article, methods/perspective note, or internal report; adjust claims and length accordingly.
4. Generate figures from canonical data with source-data tables and accessible palettes; review claims against figures.
5. Independent DHFR MD validation before any temporal-wave claim is elevated.
6. Human authorship accountability and AI-use/verification notes per target venue policy.
