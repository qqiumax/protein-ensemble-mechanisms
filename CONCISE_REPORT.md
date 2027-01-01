# Protein Ensemble Mechanisms — Current Synthesis and Central Next Question

**Date:** 2027-01-02. **Status:** internal interim report on corrected data after the χ1 axis-bug fix. Not peer reviewed, not a manuscript. All numbers are from corrected canonical outputs; pre-correction values are not reused. “Tier 1 candidate” is a project-defined measurement-level status, not mechanism proof; “Tier 0 explanatory” is exploratory old-data interpretation below Tier 1.

## 1. Bottom line

ENSEMBITS and SLAE show a **moderate, reproducible measurement-level convergence** on local ensemble heterogeneity across three non-homologous enzymes. Our newest and most important interpretation is that **a substantial part of this shared covariance is mediated by the same persistent local backbone-neighborhood geometry**, not two independent representations discovering unrelated hidden biology. Explicit ENSEMBITS input-space backbone geometry statistically removes roughly two-thirds of the shared linear E–A covariance after conventional covariates, though a smaller positive residual association remains; the three-protein LOPO evidence is preliminary, not definitive generalization.

At the same time, a direct perturbation probe on the actual archived SLAE encoder proves that SLAE has **strong capacity to sense side-chain-only chemical-geometry changes that ENSEMBITS cannot see by construction**. What remains unidentified is which natural variation in SLAE residual A reflects that extra chemical sensitivity beyond backbone geometry. This is now the central next question.

## 2. Data and definitions

- Discovery set: DHFR (`3dau_A`,159 aa), RNase A (`7rsa_A`,124 aa), ferredoxin–thioredoxin reductase catalytic chain `2pu9_A` (110 aa); ATLAS v2 MD, three 100 ns replicas each, P100 frames =300 frames/protein, **393 residues** total. Held-out panel and independent DHFR MD are not in the old-data analyses.
- E = ENSEMBITS continuous-latent replica-divergence residual z-score (`resid_z`); A = SLAE angular-plasticity residual z-score (`slae_angular_resid_z`); C=(E+A)/2 shared in-phase score; D=E−A discordant score (positive ENS-dominant); BW_z = raw continuous ENSEMBITS latent divergence before residualization.
- G = explicit ENSEMBITS input-geometry metrics reconstructed from P100 backbones: relative-frame rotation/translation dispersion, own/neighbor dihedral dispersion, K=16 neighbor turnover. B = conventional raw covariates (CA/side-chain RMSF, RSA, DSSP H/E).

## 3. What is now stable

### 3.1 Moderate shared continuous signal
Full-trajectory Spearman E–A: **+0.274/+0.390/+0.374** (DHFR/RNase A/2pu9); after nine token-nuisance metrics partial **+0.274/+0.220/+0.248** (bootstrap 95% CIs exclude0); 51/51 windows positive. Shared residual rank variance is only ~7.5–15.2%; most variance is model-specific. This is convergence between two pretrained representations of the same trajectories, not independent experimental replication.

### 3.2 Agreement and disagreement are orthogonal coordinates
E and A standardized (SD≈.997 each): C SD **0.824**, D SD **1.124**, Corr(C,D)≈0. Orthogonality is algebraic at equal variance, but means C and D are independent coordinates; the four ENS-only/SLAE-only/both-high/other labels are threshold quadrants/tails, not biological classes.

### 3.3 Structural contrast: ENS extremes on helix backbone geometry, SLAE/both extremes on coils
Helix occupancy means: ENS-only **.652** (n=18), SLAE-only .213 (n=19), both-high .225 (n=20), other .283 (n=336); coil .218/.565/.677/.450. ENS-only helix-dominant **66.7% vs other28.3%** (Fisher OR5.07,p=.00116). Yet continuous E,A,C,D are linearly neutral to secondary structure (Kruskal p=.850–.987, eta²≤.0003), and continuous helix-occupancy adjusted effects are null. It is a **tail-selection composition difference**, not global helix residual shift.

Original papers show ENSEMBITS ([Shi & Oliver 2026](https://arxiv.org/abs/2605.13789)) sees per-frame K=16 Cα-nearest-neighbor relative backbone frames + neighbor φ/ψ, no sequence/side-chain atoms, trained on MD ensembles; SLAE ([Chen et al. 2025](https://doi.org/10.1101/2025.10.03.680398)) sees all heavy atoms within8 Å (atom types, distances, directions), pretrained on static structures for all-atom reconstruction/sequence recovery/Rosetta energy. This architecture difference motivates the modality hypothesis.

### 3.4 The ENS helix extreme is persistent between-replica backbone-neighborhood geometry, not bulk flexibility
Using the official archived descriptor implementation on existing P100 backbones:
- Raw BW_z tracks **between-replica** input-geometry separation: Spearman **+.887** relative-frame rotation, **+.863** translation Å, **+.802** neighbor dihedrals; vs within-replica +.351/+.351/+.149. Because BW_z is itself a between/within latent contrast this is architecturally expected, but confirms it tracks literal input geometry rather than arbitrary latent noise.
- Helices as a whole are **less** flexible than coils (own-dihedral RMS .112 vs .248; CA RMSF .748 vs1.191 Å). Within helices, E tracks between-replica rotation/translation/dihedral separation (**+.586/+.587/+.509**) far more than within-replica rotation/translation (+.007/+.125); per-protein E–between rotation DHFR+.600,RNase+.829,2pu9+.715 (within +.055/+.200/+.117).
- Helical ENS-only residues (n=12) vs other helices (n=104): between-replica rotation .1038 vs .0670 (p=.0004), translation .7645 vs .4968 Å (p=.00073), dihedrals .1123 vs .0594 (p=9.1e-6); within-replica rotation/translation indistinguishable (p=.42/.80). CA RMSF slightly higher (.882 vs .733,p=.025) but still below coil mean1.191; between-replica effects dominate. Reading: **replica-specific but internally persistent local helical backbone-neighborhood substates/sampling offsets**, not “helices more flexible.” Three same-start replicas cannot separate functional substates from replica/force-field drift; RNase between-ratios largest with global relaxation as alternative.

### 3.5 Continuous latent residual is not token flipping; token instability largely shadows continuous dispersion
Helices have mildly higher ENS token instability overall, yet helical ENS-only combines high continuous residual with relatively stable tokens (L0 half agreement .833 vs .681, diff +.152 CI[−.030,+.309]; L0 full divergence .333 vs .463, diff −.130 CI[−.401,+.163]; n12 vs95). L0 divergence tracks raw continuous BW_z **+.443** overall (RNase+.609,2pu9+.429,DHFR+.137). BW_z alone explains E R².643(LOPO+.295), C .470(+.211), D .175(+.081), A .109(+.045); adding the whole token block raises in-sample R² only +.019(E)/+.041(A)/+.029(C)/+.032(D), with LOPO +.014(E)/−.012(A)/−.005(C)/+.014(D). After BW_z, token coefficients mostly vanish for E; small within-protein residual token increments exist only RNase/2pu9 SLAE/shared residual. Token instability is mainly a discrete shadow/readout of continuous latent dispersion from the same encoder, not a large independent quantization contaminant; same-encoder overlap is still not independent physical validation.

### 3.6 Discordant D is relatively token-independent but physically unexplained
D–L0 divergence +.088; tokens add ~.014 LOPO beyond BW_z. Across all existing raw descriptors (RSA, CA/side-chain RMSF, DSSP, collective Cα PCA, H-bond proxy, polar/packing contacts, χ1–χ3 amplitudes), max univariate |Spearman| with D≈.17; core raw block D R².054, adjusted.023, **LOPO−.082** (overfits). Same block C R².114,LOPO+.042 small raw component. Explicit ENS input geometry also predicts D poorly (R².048,LOPO−.015). D remains open between representation-specific sensitivity/noise, unmeasured physical modality, or residualization differences; no further in-sample feature stacking is warranted.

### 3.7 NEW CENTRAL INSIGHT — shared covariance is partly backbone-geometry-mediated; SLAE has proven side-chain sensitivity capacity
**How much shared E–A covariance is explained by explicit ENS backbone-neighborhood geometry?**
- Raw n393 E–A Pearson **.365** (Spearman .339). Protein FE + five G metrics predict A R².176, E R².091; residual correlation after removing G: **Pearson .288/Spearman .239**; per-protein G-only residual DHFR .209/RNase .321/2pu9 .38 positive.
- With conventional B + G (n377), raw E–A Pearson .355/Spearman .333 → residual **Pearson .210/Spearman .157**. Shared linear r² falls .126→.044, i.e. **~65% of shared linear variance statistically accounted for by B+G** (in-sample removal upper bound; not causal proof). A smaller positive shared residual remains.
- Interpretation: **Hypothesis 1 is supported — substantial convergence arises from shared sensitivity to persistent local backbone-neighborhood geometry.** It does not establish independent hidden biology. “Beyond five G scalars” is not yet “beyond all backbone information”: nonlinear backbone geometry or common encoder structure may remain. LOPO uses only three protein folds and is preliminary transfer evidence.

**What does SLAE detect beyond ENS-accessible geometry? Direct probe on the actual archived SLAE checkpoint** (`autoencoder.ckpt`, same weights as project extraction; no retraining):
- Perturbation: on each static ATLAS PDB, rotate all heavy side-chain atoms beyond CB by **+120° around CA→CB** for every rotatable residue (321/393; GLY/ALA/PRO excluded); N/CA/C/O and CB fixed. ENSEMBITS input uses only N/CA/C backbone, so this side-chain-only perturbation leaves its input/descriptor exactly unchanged by definition.
- SLAE encoding repeat noise median L2 ≈3.8e-6. Rotatable residues embedding shift median **L2 4.16, relative .289, cosine .962** (~10^6× noise): **SLAE strongly senses side-chain chemical geometry invisible to ENSEMBITS.** Non-rotated 72 GLY/ALA/PRO also shift median L2 3.26/relative.175 through neighbor-environment remodeling.
- Sensitivity pattern is **not** highest in exposed coils: rotatable helix median L2 4.638/rel .3355, strand4.519/.2816, coil3.562/.2623; buried5.133/.3057 vs exposed3.463/.2673; highest helix-buried5.732/.352, lowest coil-exposed3.123/.251. SLAE-only median3.806/.287 vs other4.191/.289. OLS adjusting rotated-atom count+protein FE: coil β−1.292 p=.0167, exposed β−1.622 p=.0374 (stronger response in structured/buried contexts). This is a synthetic +120° probe, not a physical rotamer/free-energy measure.
- Crucially, **natural A is not simply this rotamer sensitivity magnitude**: among rotatable residues A vs probe L2 ρ+.014, relative+.146; A orthogonalized against G vs relative Δ+.159 only weak. Natural A may mostly track backbone environment, or more specific directional/electrostatic chemistry, or representation noise. Capacity exists; natural residual source unknown.

### 3.8 Handcrafted SLAE environment proxies mostly reduce to conventional mobility and add little beyond G
- External heavy-atom radial environment fingerprint (8 Å, element-resolved C/N/O/S, neighbor-residue sets): relative total dispersion tracks CA RMSF .885, side-chain RMSF .829, RSA .826; SLAE A only +.179. SLAE-only not a distinct extreme; no exposed/charged coil specificity. Replica-persistent env between/within ratio tracks raw BW_z +.751,E+.523,C+.457,A+.234; within coils A–ratio +.367 (all three proteins positive modest) but generic, not exposed-polar.
- Internal own-side-chain local-coordinate/pair-distance shape: local RMS tracks raw side-chain RMSF .840(relative .886), χ1 .625–.757; A only .175–.196; pure pair-distance shape vs A +.009(n341). SLAE-only local RMS .834 vs other .636 but both-high .862 not lower; no specific axis.
- Incremental OLS/LOPO for A n377: conventional baseline B R².050/LOPO−.004; +internal shape S .139/+.047; +external env E .201/+.072; +explicit ENS geometry G .325/**+.249**; G+S .339/+.239; G+E+S full ~.359/+.206. Env/internal blocks add modest out-of-sample over B but no gain beyond G. Shared C G+.199→G+S+.221 small; full+.166. D/E blocks non-generalizing in full models. Thus radial/internal proxies do not identify a specific natural SLAE-only chemical signal, though they do not refute exact learned directional/energetic sensitivity that coarse handcrafted descriptors miss.

## 4. Boundaries

- Stable: moderate measurement-level convergence; orthogonal C/D; helix-rich ENS-only vs coil-rich SLAE-only tail composition; ENS helix signal maps to explicit persistent between-replica backbone-neighborhood geometry; token instability is largely continuous-latent shadow; D unexplained; SLAE actual encoder responds strongly to side-chain-only geometry invisible to ENS.
- Open/unproven: physical/biological meaning; function/mechanism/causality/allostery; what natural SLAE residual detects beyond backbone geometry; encoder bias vs genuine complementarity; only one ENSEMBITS checkpoint and one archived SLAE base model; no alternative-checkpoint ablation fabricated. Synthetic large-angle probe is not natural dynamics or energy.
- Not stable: DHFR discovery temporal envelopes remain Tier0 frozen prediction awaiting independent full MD; earlier selective-group mechanistic leads were weak/conventional/withdrawn.

## 5. Central next investigation

**Central question: What does SLAE detect beyond the geometric information already accessible to ENSEMBITS, and is any of it reflected in the natural trajectories rather than only in synthetic sensitivity?**

Working framework:
1. Define **A-specific residual** A⊥B,G (prefer cross-fitted/held-out prediction of G to avoid in-sample overfitting; current removal is upper-bound).
2. Test whether A⊥G tracks real SLAE side-chain chemical sensitivity, not backbone environment:
   - Prefer **single-residue/local controlled perturbations** instead of rotating all side chains simultaneously, measuring own-residue SLAE embedding Jacobian/sensitivity cleanly without neighbor contamination; compare side-chain-only rotamers/atom-type or chemical changes at matched magnitude in coils vs helices/exposed vs buried.
   - Test richer directionality/energetics candidates: aromatic/hydrophobic packing, directional H-bond/electrostatic/solvation changes, charged interaction rewiring, rotamer strain; pre-specify rather than fishing.
   - Also test nonlinear backbone features: SLAE receives backbone atoms too, so part of A beyond five G scalars may still be backbone-mediated.
3. Require replication on independent trajectories/force fields/held-out proteins; three protein-level folds are preliminary. DHFR independent MD is running; frozen primary validation rules unchanged. No new large experiments or writing polish until this central question is advanced.

## 6. Running jobs and reporting cadence

- DHFR independent MD seed `20271101`: last recorded **76.89 ns/100 ns** at 2027-01-02 00:33:52 +08:00; worker/queue alive, `done.json` absent. Passive monitoring only; no partial-trajectory scoring.
- Reports are milestone-based and spaced out; no repetitive per-round status messages. All calculations above are old corrected data or synthetic perturbations of existing checkpoints; no new MD/training/external downloads.

## 7. Evidence pointers

Core canonical: `05-analysis/results/slae_panel/cross_model_disagreement_with_chi123.csv`, `cross_model_three_enzymes_report.md`, `cross_model_disagreement_report.md`. Synthesis ledger: `05-analysis/nuance_interpretation.md` (N1–N14). Deep-dive outputs in `05-analysis/results/representation_deep_dive/`: `ens_input_geometry_summary.md/.json`, `sla_env_geometry_summary.md/.json`, `sla_internal_shape_summary.md/.json`, `slae_sidechain_probe_summary.md/.json`. Scripts under `05-analysis/scripts/` (`audit_ens_input_geometry.py`, `audit_slae_local_environment.py`, `audit_slae_internal_sidechain_shape.py`, `probe_slae_sidechain_rotamer_sensitivity.py`). Full project ledger: `REPORT.md`, `05-analysis/discovery_log.md`, `05-analysis/NEXT_ACTIONS.md`, `.dsh/continuation_state.json`.
