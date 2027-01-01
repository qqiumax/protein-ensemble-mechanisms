# protein-ensemble-mechanisms — exploratory signal report

**Date:** 2027-01-01 (Asia/Shanghai)  
**Status:** interim, exploratory, not peer reviewed. All findings below are Tier 0 leads unless stated otherwise.  

> **POST-CORRECTION NOTICE:** a χ1 axis bug in the old covariate script was fixed. Reliable rebuilt values: full-trajectory SLAE×ENSEMBITS residual ρ=+0.274 (DHFR), +0.390 (RNase A), +0.374 (`2pu9_A`); token-adjusted partial ρ=+0.274/+0.220/+0.248 with CIs excluding zero; window-overall ρ=+0.195/+0.286/+0.234, all 51 windows positive. Corrected DHFR region envelopes remain qualitatively intact. Corrected consensus top DHFR now Gly121/Ala143/Asp122/Glu120/Thr123 (Met20-end no longer top). Agreement/disagreement group counts, temporal-handoff and sidechain-mobility numerical values below from the pre-fix version are superseded by the canonical files in `results/slae_panel/` (corrected versions overwrote the old canonical files); old descriptive numbers should not be cited.
**Scope:** discovery-first analysis of native protein conformational ensembles with SLAE and ENSEMBITS. The aim is to identify residue-level signals not exhausted by conventional structural/flexibility descriptors, then test whether they can help explain protein phenomena.

## 1. Summary

- Discrete replica-divergent ENSEMBITS tokens (rDET) are real but sparse and window-sensitive. Four independent raw backbone-geometry readouts did not show that strict rDET generally marks a local mobility or dihedral-distribution difference.
- A smoother candidate emerged: replica divergence of the **pre-quantization 128-D ENSEMBITS latent**, `BW_z`. It is only weakly-to-moderately correlated with local flexibility/chemistry and retains a large residual component beyond conventional covariates.
- On the first newly downloaded independent enzyme, E. coli DHFR, strict L0 rDET was extremely sparse (1/159) and did not coincide with high continuous divergence. Time-resolved `BW_z` residual revealed sequential envelopes over known dynamic loop regions (Met20-end, FG-core, C-terminal 142–150). These envelopes were robust to window length, overlapping windows and random-split seeds, but remain a single-protein Tier 0 lead.
- The second new enzyme, bovine pancreatic RNase A (`7rsa_A`, 124 aa), strongly reproduced the discrete-rDET ↔ continuous-residual association (15/124 strict L0 rDET; residual z p≈8.7×10⁻⁵, Cliff's δ≈0.60). In contrast to DHFR, its protein-wide median `BW_z` increased progressively across windows, defining a second temporal regime rather than DHFR-like localized waves.
- We completed new SLAE P100 embeddings for all three new enzymes (DHFR, `2pu9_A`, RNase A). SLAE angular-plasticity residuals correlated positively with ENSEMBITS latent residuals after the same conventional-covariate adjustment in all three: Spearman +0.321/+0.355/+0.394 (residue-bootstrap CIs exclude zero), and all 51 time-window correlations were positive (overall +0.231/+0.250/+0.291). Token-instability controls attenuate `2pu9_A`/RNase correlations to partial Spearman +0.213/+0.234 (DHFR +0.339 unchanged), showing partial shared quantization-boundary structure. This independently pretrained cross-representation convergence promotes the **continuous ENSEMBITS latent-residual candidate** to **Tier 1 (candidate signal)** at measurement level; it remains a moderate, partly token-coupled correlation and is not a mechanism claim.
- A third new enzyme, ferredoxin-thioredoxin reductase catalytic chain (`2pu9_A`, 110 aa), again replicated the continuous-residual association strongly (9/110 strict L0 rDET; `BW_z` median 4.58 vs 1.73, p≈2.0×10⁻⁴; residual-z p≈2.6×10⁻⁴, Cliff's δ≈0.70). Its highest-residual cluster, Glu77–Met81, includes the strict-rDET triad Cys78/His79/Cys80 mapped to a [4Fe–4S] ligand, a regulatory histidine and the redox-active disulfide partner; Glu77 is a UniProt binding-site residue. This is a Tier 0 convergence on an annotated active-site region, but a CPU raw-geometry audit shows the ATLAS apo/protein-only trajectories contain free thiols and no Cys50–Cys80 disulfide (all Sγ–Sγ >3 Å), with Cys78 cluster geometry differing strongly in R3. The hotspot may therefore reflect cofactor-free cluster relaxation rather than native holoenzyme function.

## 2. Data analyzed

All trajectories are ATLAS v2 protein-only, aligned, 100 ns, three independent replicas (R1–R3). Quantities below use 100 frames at 1 ns spacing, t = 1–100 ns (P100).

| Chain | Protein / role | Length | Tier-0 result |
|---|---|---:|---|
| `2qev_A` | *Anopheles gambiae* D7-related 4; pilot | 145 | strict L0 rDET 3/145 |
| `3mx7_A` | human FAIM1; pilot | 90 | strict L0 rDET 3/90 |
| `1utg_A` | rabbit uteroglobin; inherited exploratory protein | 70 | strict L0 rDET 7/70 |
| `4xo1_A` | E. coli GnsA; inherited exploratory protein | 60 | strict L0 rDET 7/60 |
| `3dau_A` | E. coli DHFR; first **new** downloaded, preselected panel protein | 159 | strict L0 rDET 1/159 |
| `7rsa_A` | bovine pancreatic RNase A; second **new** downloaded panel protein | 124 | strict L0 rDET 15/124 |
| `2pu9_A` | S. sp. ferredoxin-thioredoxin reductase catalytic chain; third **new** downloaded panel protein | 110 | strict L0 rDET 9/110 |

`1utg_A` and `4xo1_A` were already present in the sibling archive and had been excluded from an earlier event study because of high flexibility/stability concerns. They are used here only as exploratory external samples. A 24-protein metadata-only panel (3392 aa) is frozen in `04-data/selected_panel.csv`. Both `3dau_A` and `7rsa_A` were completed and analyzed for this version of the report.

## 3. Methods

- **ENSEMBITS:** reported checkpoint `bioemu_cath_misato_lam10`, input N/CA/C only. Full P100 token tuple `(L0,L1,L2)` plus K=10 random balanced 50/50 frame splits per replica. Secondary seeds use independent seed bases.
- **Strict discrete rDET:** for each replica, all 10 half-splits give the same token and the full-ensemble token equals that half token; across the three replicas full tokens are not all identical. L0 is primary; L1/L2 are exploratory.
- **Continuous latent divergence:** let `z` be the 128-D encoder output before residual quantization. For each RL, encode 20 random 50-frame halves. `B_z` = mean distance between half-ensemble latents from different replicas; `W_z` = mean distance between paired halves from the same replica; `BW_z = B_z / W_z` (matched P=50).
- **Conventional covariates:** Cα RMSF, χ1 circular variance (Gly/Ala zero-filled with indicator), and relative solvent accessibility (Shrake–Rupley RSA), computed on the same P100 grid.
- **Residualization:** `log(BW_z)` regressed on protein fixed intercepts and conventional covariates. The four-protein decomposition uses protein + log local RMSF (M1) and adds χ1/has-χ1/RSA (M2).
- **Independent raw-geometry checks for strict rDET:** replica-vs-time-half energy-distance ratios for φ/ψ circular means, full φ/ψ distribution, local Cα distances to sequence neighbours i±1…±4, and the sorted distances to the 15 nearest other Cα atoms.
- **Time-window spectrum:** DHFR split into non-overlapping 20 ns windows and overlapping 20 ns/10 ns windows with 5 ns stride. Each window is residualized on same-window RMSF plus χ1/RSA. Windows are exploratory, overlapping and not independent replicates.

## 4. Results

### 4.1 Strict discrete rDET is sparse and not a simple raw-geometry marker

Full-P100 strict L0 positives were: `2qev_A` Asp60/Thr102/Thr129; `3mx7_A` Lys29/Met45/Lys47; `1utg_A` 7 sites; `4xo1_A` 7 sites; `3dau_A` Glu80 only. Early-window P90 candidates largely did not persist over the full 100 ns.

For the six pilot/extra proteins, strict L0 rDET was not overall elevated in any of the four raw-geometry energy-distance ratios (one-sided Mann–Whitney p ranged ~0.29–0.68). Some individual sites were high (e.g. `2qev_A` Thr102) and others low. Raw readouts were insensitive to higher-order combinations of neighbour geometry encoded by ENSEMBITS, or token flips are partly boundary effects; they did not validate a general “local multistability” interpretation.

### 4.2 Continuous latent divergence is the stronger candidate

In the two pilots, strict L0 rDET had higher matched-P `BW_z` than other residues:

| Protein | rDET `BW_z` | Other median | one-sided p |
|---|---|---|---:|
| `2qev_A` | 3.065, 2.458, 3.410 | 1.81 | 0.0095 |
| `3mx7_A` | 2.331, 2.687, 2.220 | 1.401 | 0.0054 |

The direction persisted in the two inherited proteins (`1utg_A` p≈0.0018; `4xo1_A` p≈0.0595). `BW_z` correlated only weakly-to-moderately with raw geometry and SLAE dispersion/residuals; it is not identical to any one conventional descriptor.

Continuous `BW_z` residue rankings were also stable to an independent split-seed set in both new enzymes: Spearman 0.979 (`3dau_A`, top-10% overlap 10/10) and 0.985 (`7rsa_A`, overlap 9/10). This is good measurement reliability but does not by itself establish functional meaning.

A CPU-only raw full-trajectory audit across the three new enzymes found only weak/non-positive overlap between the continuous latent residual and local raw mainchain φ+ψ circular variance: Spearman +0.175 for DHFR, −0.091 for RNase A and −0.309 for `2pu9_A` (and +0.231/−0.187/−0.210 against `BW_z`). High-latent sites such as DHFR Asp122, RNase Ser32/Ser15 and 2pu9 Thr3/Cys80 are not raw-dihedral-variance top sites. This supports non-redundancy with a coarse local raw-torsion measure, not functionality; see `05-analysis/results/cpu_dihedral_audit/README.md`.

### 4.3 A substantial residual beyond conventional flexibility and chemistry

Across four proteins and 365 residues, variance in `log(BW_z)` decomposed as:

| Model | R² |
|---|---:|
| M0: protein fixed intercepts only | 0.581 |
| M1: + log local Cα RMSF | 0.605 |
| M2: + χ1, has-χ1, RSA | 0.614 |

Thus protein-level global dynamic scale explains most variance; local conventional covariates add only ~3 percentage points; ~38.6% remains unexplained. In the M2 residual, strict rDET residues were higher with medium-to-large effect sizes: Cliff's δ = 0.75 (`2qev_A`), 0.84 (`3mx7_A`), 0.64 (`1utg_A`), 0.38 (`4xo1_A`), all four in the same direction. rDET is derived from the same encoder, so this is internal representational evidence, not independent physical validation.

The residual is **not a fixed residue hotspot**: early-window and full-trajectory residuals correlated only weakly (~0.22) and top-decile overlap was partial. It behaved more like a residue × time-window state.

### 4.4 E. coli DHFR: new independent protein

The archive was verified (351,623,997 bytes; SHA-256 `f5ad346eac8442e9ab07146c03a91ae71fa2ffc24fc9d6d3cf207823f1b1087f`; ZIP CRC passed), extracted and QC-checked: three `(100,159,3,3)` backbone ensembles.

- L0 within-replica half agreement ≈0.883. Strict L0 rDET was only **Glu80 (1/159)**; no L1, and L2 had Asp70. At ≥90% stability, L0 added only Lys38.
- Glu80 was unexceptional in continuous readouts (`BW_z` z≈+0.16, conventional residual z≈+0.45). Discrete token flips and continuous divergence dissociate; continuous `BW_z` is now the primary exploratory readout, discrete rDET an auxiliary flag.
- High full-trajectory residual sites included buried-core residues (Ile5, Ile91, Ile94, Cys85, Val13) and C-terminal/loop residues (Asp142, Glu120, Asp122, Gly121). Classical catalytic Asp27/Phe31 had below-average residual. This is hypothesis-generating, not a functional claim.

### 4.4b Bovine pancreatic RNase A: second new enzyme, replication of the continuous-residual association

The `7rsa_A` archive was verified (261,874,356 bytes; SHA-256 `abcf28d272dc0dbd5babb6db95bf9c4c250a5eaa9f45d75b209abe8762d508c8`; ZIP CRC passed) and three `(100,124,3,3)` backbone ensembles were extracted.

- Within-replica L0 half agreement ≈0.851. Strict L0 rDET was **15/124**, L1 strict 3, L2 strict 1; cross-level convergence at ≥90% included Gln11 (L0+L1) and Asn103 (L1+L2). L0 strict residues included catalytic/active-site-region Lys41 and His48, although the list also contained many serines; this is not by itself a functional enrichment test.
- Whole-protein median `BW_z` was high (≈3.09), despite modest mean Cα RMSF (≈1.11 Å). Strict L0 rDET residues had much higher continuous divergence than others: median `BW_z` 5.482 vs 2.883 (one-sided Mann–Whitney p≈1.7×10⁻⁴).
- Within-protein residualization on log local RMSF, χ1 and RSA (R²≈0.112) gave the same separation: strict rDET residual-z median +1.061 vs −0.280, p≈8.7×10⁻⁵, Cliff's δ≈0.60. Strong residual sites included Ser32, Gln101, Val118, Asn24, Ser15, Ser80, Gln28, Gly88 and catalytic-region histidines; disulfide-bonded cysteines tended to have low residual, arguing against a simple disulfide artifact.
- Unlike DHFR, RNase A's whole-protein median `BW_z` increased progressively across 20 ns sliding windows (≈1.24 at 1–20 ns to ≈2.9 at 81–100 ns), with highly persistent residue rankings (adjacent-window residual Spearman≈0.91; Gln101, Val118 and Ser32 recurred in the top 10 in most windows). This is a second temporal regime—global progressive replica divergence with persistent hotspots—rather than DHFR's stable baseline with localized sequential waves.
- **Source of the RNase A global trend:** raw Cα RMSD to the starting frame rose to plateaus of ≈2.18 Å (R1), ≈1.58 Å after an initial decrease (R2), and ≈3.08 Å (R3), with replica-specific times. Whole-protein median `BW_z` tracked mean raw Cα RMSD across windows (Spearman ≈0.966) and mean raw φ/ψ divergence (≈0.801), while global φ/ψ divergence rose from ≈0.058 to a plateau ≈0.085–0.093. Thus RNase A's rising global scale is largely conventional non-stationary relaxation/drift, plausibly including post-ligand-removal relaxation and force-field sampling. In contrast, the persistent *residual hotspots* were not uniformly explained by local φ/ψ divergence (e.g. correlations −0.35, −0.35 and ≈0 for Gln101, Val118 and Ser32). The global rise is therefore a caution/quality signal, not by itself a new mechanism; the residue-level residual remains the candidate.

RNase A therefore independently supports the continuous `BW_z`/residual signal and its dissociation from simple local flexibility/RSA/χ1. It does not replicate DHFR's specific wave pattern; instead it shows that the time-resolved readout distinguishes different modes of ensemble heterogeneity. Both new enzymes remain Tier 0 and require independent trajectories/force fields and formal functional testing.

### 4.4c Ferredoxin-thioredoxin reductase catalytic chain (`2pu9_A`): third replication and active-site convergence

The third new archive was verified (241,632,588 bytes; SHA-256 `81570429321a889a45fe13f7ebee67f41337138ea3477459639a33d37e1add2d`; ZIP CRC passed) and three `(100,110,3,3)` backbone ensembles were extracted.

- L0 within-replica half agreement ≈0.852. Strict L0 rDET was **9/110**: Thr3, Leu26, Ser27, Arg73, **Cys78, His79, Cys80**, Leu84 and Ser108; strict L1/L2 were zero; at ≥90% stability, Ser27 converged across L0+L1.
- Whole-protein median `BW_z` was low (≈1.81, mean Cα RMSF ≈0.85 Å), consistent with a stable enzyme. Nevertheless strict L0 rDET had much higher continuous divergence: median `BW_z` **4.576 vs 1.733** (one-sided p≈1.97×10⁻⁴).
- Within-protein residualization on log RMSF, χ1 and RSA (R²≈0.127) replicated the separation: residual-z median **+1.308 vs −0.317**, p≈2.62×10⁻⁴, Cliff's δ≈**0.701**. This is the third new enzyme with a medium-to-large continuous-residual association.
- The strongest full-trajectory residuals concentrated in **Glu77–Met81**: Glu77 (z≈3.78, `BW_z`≈11.43, highest in the protein), Cys78/His79/Cys80 (strict rDET; residual z≈1.93/1.31/1.82), Met81 (≈1.65) and Met72 (≈1.97). Thr3, Lys2 and Ser108 were also high.

**Annotation mapping.** UniProt Q55389 has an 8-residue N-terminal extension relative to the ATLAS construct; after exact sequence alignment (UniProt position − 8 = ATLAS position), the mapped functional sites are:

- active-site nucleophile Cys58 → ATLAS **Cys50**;
- redox-active disulfide Cys58–Cys88 → ATLAS Cys50–**Cys80**;
- [4Fe–4S] binding/ligand cysteines UniProt 56/75/77/86 → ATLAS Cys48/Cys67/Cys69/**Cys78**;
- UniProt Site87 (enhances nucleophilicity of active-site Cys) → ATLAS **His79**.

Thus strict rDET residues **Cys78 (Fe–S ligand), His79 (regulatory site) and Cys80 (redox disulfide partner)** all belong to the annotated catalytic/redox apparatus, and neighbouring Glu77 is a binding-site residue with the highest continuous residual. This is not a generic “all cysteines are dynamic” effect: Cys48, Cys67 and Cys50 had low/moderate residuals, whereas the Cys78–His79–Cys80–Glu77 cluster stood out. The convergence is post hoc and from one protein/trajectory set, but it is the clearest Tier 0 functional-microenvironment clue so far and motivates a preregistered redox-site/perturbation analysis.

**CPU raw-geometry audit (important caveat):** on all original frames, raw φ+ψ circular-variance sum correlates *negatively* with latent residual-z (Spearman ≈−0.31) and `BW_z` (≈−0.21); latent-top residues such as Thr3, Cys80 and Glu77 are not top raw-dihedral-variance residues. Thus the latent cluster is not a simple restatement of raw backbone φ/ψ flexibility. However, all ATLAS cysteines are free CYS and the protein-only archive contains no Fe–S cofactor. Cys50–Cys80 Sγ–Sγ medians are 4.23/4.96/4.14 Å in R1/R2/R3 with zero fraction below3 Å, so the annotated oxidized disulfide is not present. Cys78 lies much closer to Cys48/67/69/80 in R3 than in R1/R2, consistent with collapse/rearrangement around a missing cofactor. The high-residual active-site cluster may therefore be a **cofactor-free relaxation artifact**, not native redox dynamics. See `05-analysis/results/cpu_geometry_2pu9/README.md`.

**Temporal behavior of `2pu9_A`:** in 17 overlapping 20 ns windows, the protein-wide median `BW_z` was relatively stable early (~1.18–1.36 through ~60 ns) and rose moderately late (~1.58–1.80 at 56–100 ns). Residue rankings were highly persistent (adjacent-window residual Spearman mean ≈0.86). The active-site cluster was a persistent hotspot rather than a single-window wave: Glu77 and Cys80 appeared in the within-window residual top 10 in all 17 windows, His79 in 15, Met81 in 13, Cys78 in 12; per-window residual-z for Glu77 remained ≈+2.46 to +4.41. Ser108 instead showed a two-state temporal pattern (high early, low mid-trajectory, high late). Thus `2pu9_A` adds a third apparent regime—**persistent active-site microenvironment heterogeneity with only moderate late global drift**—and should motivate perturbation tests rather than a universal temporal law. It remains Tier 0 and post hoc.

### 4.5 Time-resolved `BW_z(r;τ)` reveals loop-region envelopes in DHFR

In overlapping 20 ns windows (5 ns stride), windowwise residual z averaged over structural regions showed ordered, sustained envelopes:

| DHFR region | Residual trajectory (20 ns windows, stride 5 ns) |
|---|---|
| C-terminal 142–150 | rises early, peaks around **31–50 ns** (~+1.8), then remains elevated (~+1.1 to +1.9) |
| Met20-end 22–26 | rises to a peak around **36–55 ns** (~+2.8), then declines smoothly |
| FG-core 119–123 | negative early, turns positive around **41–60 ns**, peaks around **61–80 ns** (~+2.5), remains elevated |

Checks:

- **Window length:** 10 ns windows (5 ns stride) reproduced the same ordering and approximate timing.
- **Split seeds:** an independent random split seed set reproduced region trajectories almost exactly (Spearman 0.990, 0.956, 0.961; Pearson 0.988–0.995).
- **Not regional mobility:** residual-z temporal profiles did not match regional mean Cα RMSF. Met20-end residual correlated −0.451 with its regional RMSF time series; FG-core timing was clearly shifted relative to its RMSF.
- Overall median `BW_z` stayed stable across windows (~1.2–1.3), and within-window conventional R² was only ~0.09–0.37.
- **Structural correlate (exploratory):** in the same overlapping windows, the minimum Cα distance between Met20-end 22–26 and C-terminal 142–150 separated across replicas. All three replicas were closed at 1–20 ns (means 4.61/4.76/5.09 Å; range 0.48 Å). By 31–60 ns, R1 remained closed (~4.5–4.7 Å), R2 was open (~7.7–8.2 Å), and R3 was intermediate (~5.2–6.3 Å), giving a between-replica range of 3.2–3.5 Å. At 61–80 ns all three were near 7.0–7.2 Å (range 0.22 Å). Across 17 windows, this range correlated with region-mean residual z for Met20-end 22–26 (Spearman +0.605) and C-terminal 142–150 (+0.637), but not FG-core (+0.078). This suggests that the early/mid latent-divergence wave tracks different replica occupancy of closed-versus-open loop-contact states; it requires confirmation in independent trajectories and with atomistic contact analysis.
- **Raw backbone torsion correlate:** using all 10,001 saved frames per replica, region-mean between-replica divergence of circular-mean φ/ψ angles tracked the latent residual envelopes across 17 windows: Spearman +0.895 for FG-core 119–123, +0.576 for Met20-end 22–26 and +0.605 for C-terminal 142–150. FG-core torsion divergence fell to a minimum around 21–40 ns, then rose to a sustained high around 56–80 ns, matching its late latent wave. This provides independent atomic-coordinate support that the time-window signal tracks real local conformational divergence.
- **Replica-pair decomposition:** internal half-split distances W stayed comparatively stable while specific cross-replica pairs drove peaks (e.g. Met20-end 31–50 ns: B12≈6.31, B23≈5.00, B13≈2.95). With only three replicas, a regional envelope can be dominated by one slowly departing trajectory; this is not yet evidence of a reproducible functional substate.

These regions overlap those highlighted in DHFR dynamics literature (Met20 active-site loop, FG loop containing Gly121). The observation is a **Tier 0 lead for a time-resolved conformational-ensemble fingerprint**, not proof of a new mechanism; it is one protein, one trajectory set, and overlapping windows do not add independent replicates.

### 4.6 A contrasting temporal regime in the two flexible inherited proteins

The same 20 ns sliding-window pipeline on `1utg_A` and `4xo1_A` did not produce stable global scales with localized wave envelopes. Their whole-protein median `BW_z` increased progressively over time (`1utg_A`: ~1.49 at window 1 to ~3.2 at windows 15–17; `4xo1_A`: ~1.65 to ~3.5), and residue rankings were highly persistent between adjacent windows (mean adjacent Spearman ~0.82–0.85) with the same top residues recurring. This suggests a different regime—global non-stationary conformational divergence/drift in highly flexible proteins—versus DHFR's stable median scale with localized loop-region time waves. It is an exploratory contrast, but it shows that a high `BW_z(r;τ)` must be interpreted together with the protein-wide temporal baseline and rank persistence, not as an automatic local switch.

### 4.7 SLAE × ENSEMBITS across three new enzymes: cross-representation convergence

We encoded all 100 P100 frames for DHFR R1–R3 with the released SLAE base checkpoint `autoencoder.ckpt`. Each replica produced `(100,159,128)` finite residue embeddings. Encoding took 413/338/460 s for R1/R2/R3 (median 4.2/3.1/4.4 s per frame; peak allocated GPU memory 3.74–3.95 GB).

- SLAE angular plasticity was highly reproducible across independent replicas (pairwise Spearman 0.927/0.923/0.914).
- Raw angular plasticity correlated strongly with Cα RMSF (ρ≈0.751) and RSA (ρ≈0.553), as in the pilot. After within-protein regression on log RMSF, χ1/has-χ1 and RSA (R²≈0.613), the SLAE angular residual remained definable.
- The SLAE angular residual-z correlated moderately with the ENSEMBITS full-trajectory residual-z across 159 residues (Spearman ≈+0.321; with `BW_z` ≈+0.289). Its highest residues included Gly121 (z≈2.57), Ser150, Ala143, His149, Asn23, Thr123, Ser148, Asp144, Met1 and Pro25—overlapping the Met20-end, FG-core and C-terminal regions highlighted by ENSEMBITS. Strict L0 rDET Glu80 was again unexceptional (SLAE residual-z ≈+0.17).
- In matched 20 ns sliding windows, the two representation residuals were positively coupled overall (Spearman ≈+0.231 over 2703 window–residue values). The within-window coupling increased from ≈+0.04 in window 1 to ≈+0.37 around 56–65 ns and remained ≈+0.28–0.34 later. Yet the temporal profiles differed: SLAE residual was already high at FG Gly121 in early windows and stayed high, whereas ENSEMBITS FG-core residual peaked later; SLAE C-terminal residual peaked later than the ENSEMBITS C-terminal envelope.

This first joint SLAE × ENSEMBITS result on DHFR argued that the candidate is not merely ENSEMBITS-internal circularity: two independently pretrained all-atom and backbone-ensemble representations see partly shared local plasticity while retaining non-identical time behavior.

**Replication in `2pu9_A` and RNase A (same existing ATLAS P100 data; no new MD).** All three replicas were encoded with the same SLAE base checkpoint for `2pu9_A` and `7rsa_A`. Angular plasticity was highly reproducible within each protein (SLAE angular-dispersion replica pairwise Spearman: DHFR 0.927/0.923/0.914; 2pu9 0.857/0.803/0.726; RNase 0.725/0.631/0.744). After residualizing each representation on the same conventional covariates, full-trajectory residue correlations between SLAE angular residual-z and ENSEMBITS residual-z were:

| Protein | n residues | Full-trajectory Spearman (residue-bootstrap 95% CI) | vs `BW_z` | Window overall Spearman | Positive windows |
|---|---:|---:|---:|---:|---:|
| DHFR | 159 | **+0.321** (0.175–0.453) | +0.289 | +0.231 | 17/17 |
| `2pu9_A` | 110 | **+0.355** (0.158–0.525) | +0.375 | +0.250 | 17/17 |
| RNase A | 124 | **+0.394** (0.231–0.535) | +0.379 | +0.291 | 17/17 |

Per-window correlations ranged +0.041–+0.373 (DHFR), +0.082–+0.440 (2pu9) and +0.206–+0.501 (RNase) across all 51 protein×window correlations; window rows are descriptive because overlapping windows/residues are not independent. `2pu9_A` SLAE top residuals included Glu77, Cys80, Cys78, Thr3 and Ser108, overlapping the ENSEMBITS hotspot cluster; RNase SLAE top residuals included Ser15, Gln28, Asp14, Ser18, Ser16 and Gln101, overlapping ENSEMBITS hotspots. The representations remain partly complementary rather than identical in timing.

**Tier decision:** the **continuous ENSEMBITS latent-residual candidate** now meets the project's Tier 1 candidate-signal package: split stability, controls against major low-order confounds, an independently pretrained orthogonal readout (SLAE residual plasticity, explicitly allowed by the protocol), and same-direction replication in three non-homologous enzymes with effect sizes and bootstrap CIs. It is **Tier 1 candidate signal at measurement level, not Tier 2 and not mechanism**. Important limits remain: SLAE/ENSEMBITS both read the same trajectories; SLAE checkpoint training overlap/fold familiarity is unaudited; rDET→`BW_z` is not used for this promotion because it is same-encoder. Full details: `05-analysis/results/slae_panel/cross_model_three_enzymes_report.md`.

**Token-nuisance follow-up:** same-encoder token metrics are not fully independent of continuous residuals. Continuous residual-z associated weakly with token rarity/half-split instability in DHFR (|ρ|≤0.23), moderately in `2pu9_A` (L0 rarity +0.389, L0 modal half-frequency −0.306) and strongly in RNase A (L0 rarity +0.542, L0 modal half-frequency −0.563). Regressing all nine L0/L1/L2 token metrics out of both sides reduced the SLAE×ENSEMBITS partial correlation to +0.339/+0.213/+0.234 (DHFR/2pu9/RNase). The cross-model coupling therefore survives but is partly token-coupled; the Tier 1 promotion is explicitly for a candidate signal, not a pure token-independent physical quantity. Files: `ensembits_token_nuisance_check.json`, `cross_model_partial_token_controls.json`.

Residue-level bootstrap for these token-adjusted partial correlations gave 95% CIs 0.198–0.475 (DHFR), 0.031–0.384 (`2pu9_A`) and 0.068–0.393 (RNase), all excluding zero; nominal exploratory p values were ≈1.2×10⁻⁵, 0.0255 and 0.0088 respectively. They are not adjusted for analytic choices and do not capture trajectory-level uncertainty.

**Off-trail direction — where the representations disagree (Tier 0 exploratory):** residual rank-shared variance is only ≈10–16%, so most standardized rank variance is unshared. Descriptive groups across393 residues:28 both-high,23 ENS-selective (`ENS residual z>1`, SLAE<0) and19 SLAE-selective (reverse). ENS-selective examples are often buried/hydrophobic or backbone-special residues with high token agreement (DHFR Ile5/Val78/Ile94; `2pu9_A` Pro71/Met72/Arg75), consistent with backbone/packing heterogeneity not expressed as all-atom angular spread. SLAE-selective examples are enriched for exposed polar/charged side chains and preserve a quiet backbone latent (DHFR Arg52/Lys106; RNase Gln55/Gln60/Arg39; `2pu9_A` Arg38), suggesting backbone-silent chemical/rotamer-neighborhood plasticity—or model-specific noise. Both-high residues are more flexible/exposed and more token-unstable, so a single averaged consensus can erase informative disagreements. These groups are post-hoc, in-sample, without external labels; see `05-analysis/results/slae_panel/cross_model_disagreement_report.md`.

**Raw-coordinate follow-up on disagreement:** from original trajectories without any encoder, mean sidechain-heavy RMSF is lowest in ENS-only residues (1.222 Å; sidechain−Cα0.389 Å), ordinary in other residues (1.368/0.458), and highest in SLAE-only (1.813/0.965) and both-high (1.857/0.749). Raw sidechain RMSF correlates +0.257 with SLAE residual-z but only +0.059 with ENS residual-z. This supports a concrete modality distinction: ENS-only sites have quiet sidechains and high backbone latent divergence, whereas SLAE-only sites have substantial raw sidechain displacement with a quiet backbone latent (or at least no ENS residual). Both AGREEMENT and DISAGREEMENT are now recorded as first-class research directions in `05-analysis/research_directions_agree_disagree.md`.

**Temporal disagreement (Tier 0 exploratory):** per-window `D_t=ENS_resid_z−SLAE_resid_z` is pervasive: mean|D_t|0.926–0.961 across proteins, ≈39–40% of window×residue observations exceed1 residual-SD, ~8–10% exceed2. Persistent ENS- and SLAE-dominant residues are numerous; e.g. DHFR Ile5/Ile94 are ENS-dominant17/17 windows, Asp127/Arg52/Lys106 SLAE-dominant17/17. Some residues show apparent handoff: DHFR Gly121 is SLAE-dominant14/17 (strong early), whereas Glu120 switches from early SLAE-dominant to sustained ENS-dominant from window9 onward; Glu120 positive D_t up to+2.48. Similar switches occur around Asn23/Asn37/Leu24/His124. This suggests possible backbone-geometry vs sidechain-environment timing differences around DHFR loops, but with three replicas/overlapping windows it remains a hypothesis requiring independent trajectories and raw per-window validation. See `05-analysis/results/slae_panel/cross_model_disagreement_report.md` §7.

## 5. Evidence tier and limitations

- **Tier 1 candidate (measurement level) for continuous ENSEMBITS latent residuals only.** This candidate passes the pre-agreed package via independently pretrained SLAE residual plasticity with positive full-trajectory and time-window convergence in three non-homologous enzymes. The effect is moderate (full-residue Spearman ≈0.32–0.39) and correlational; both representations read the same trajectories. The DHFR temporal waves and `2pu9_A` functional interpretation remain Tier 0/open, no mechanism has reached Tier 2.
- Four-protein residual models use 2 stable pilots + 2 flexible inherited proteins, not the 24-protein panel. Only one preselected new protein (DHFR) is complete.
- rDET and `BW_z` come from the same encoder; their alignment is partly internal. Raw geometry checks were negative overall and cannot yet assign a physical mechanism to the residual.
- Functional enrichment against catalytic/allosteric/binding sites has not been powered or tested; no causal or experimental claim is made.
- Windows are arbitrary and exploratory; overlapping windows are correlated. The temporal ordering itself is a hypothesis, not yet replicated in an independent trajectory or force field.
- ATLAS is CC-BY-NC 4.0; data are not redistributed in this repository.

### 5.1 Self-audit of homology and circularity

A dedicated audit is in `05-analysis/self_audit_homology_circularity.md`. Key points:

- The six analyzed proteins share 0–11.5% pairwise global sequence identity and belong to distinct ECOD families; DHFR–RNase A cross-enzyme replication is therefore not same-family homology. They are nevertheless classical PDB folds, not a random unseen-fold sample.
- Pretraining overlap is **only partially audited, mostly unresolved**. SLAE trained on a sequence-augmented CATH set; ENSEMBITS trained on BioEmu-CATH + MISATO. A CPU/network audit of both BioEmu-CATH ZIP central directories (MSR_cath2: 1,043 domain directories; ONE_cath1: 50) and all 16,972 MISATO split-list PDB IDs found no exact project target (`2qev,3mx7,1utg,4xo1,3dau,7rsa,2pu9,1huf`) or locally checked alternative E. coli DHFR crystal ID (`1RX2,1RX7,1RX9`). Direct exact-ID overlap with both ENSEMBITS corpora is therefore absent. However homologous CATH domains/complexes with other PDB IDs were not mapped and SLAE training sets remain unaudited; fold-familiarity risk is not removed. See `05-analysis/dhfr_validation/training_overlap_audit_biocath.md`.
- The rDET→`BW_z` association is partly circular: both come from the same encoder. It establishes that continuous latent divergence is the smoother underlying readout, not independent validation. Residuals after regression are orthogonal to included covariates by construction; “not explained by these covariates” does not equal “new physical mechanism”.
- The SLAE × ENSEMBITS residual correlation is cross-representation (different pretraining and input modalities) and therefore less circular, but both read the same trajectory frames and could encode shared physical motion.
- DHFR loop regions were named after seeing the residual peaks and then tested in the same trajectories/windows: post-hoc selection risk. Seed/window robustness tests numerical stability, not independent biological replication. Reported p-values are exploratory and unadjusted.

The defensible current claim is a **measurement-level Tier 1 candidate signal**: ENSEMBITS continuous latent residuals are reproducible and partially shared with independently pretrained SLAE residual plasticity in three non-homologous enzymes, with coherent DHFR time/structural correlates still awaiting independent MD. A new biological mechanism, general temporal law, causality or Tier 2 validation is not yet established.

## 6. Next steps

0. **Frozen confirmation target:** `05-analysis/frozen_predictions/dhfr_time_envelopes_v1.json` (SHA-256 `7AA4A5C37DD93C0B746509041E13744F992CAEBFBD65402521D4722BC3E1E3BA`) fixes the DHFR regions, windows, primary contrasts, physical correlates, independent-cohort criteria and downgrade rules before validation data exist. ATLAS R1–R3, more split seeds or other proteins do not validate this timing claim.
1. **Primary (in progress):** six independent 100 ns E. coli DHFR trajectories (seeds 20271101–06) are queued for sequential execution on OpenMM CUDA/mixed precision with amber14/TIP3P, explicit solvent, 300 K/1 bar and fresh velocities/solvent. A concurrent six-worker launch was stopped at <0.4 ns per run in favour of single-worker sequential monitoring; those partials are discarded. A 100 ps CUDA engineering benchmark ran at ~225 ns/day for 23,860 atoms; the single long-run worker is sustaining ~221 ns/day (~10.9 h per 100 ns). These are new integration trajectories outside ATLAS, but at this writing they are running/unanalyzed and represent only one condition/starting structure. Completion and at least a second condition/force field are still required before testing the frozen prediction without reselecting regions or windows.
2. Test model-free contacts/torsions and at least one independently trained representation out-of-sample; audit and, where possible, remove checkpoint/training overlap with target folds.
3. For `2pu9_A`, preregister the active-site cluster prediction and test it with matched-control perturbations and functional readouts (redox activity, disulfide/Fe–S state); do not treat post-hoc annotation overlap as confirmation.
4. Continue the remaining panel as external exploratory replication, but do not count a new protein with a different temporal pattern as validation of the DHFR timing claim.
5. Once a stable readout is independently confirmed, test association with independent functional annotations or phenotypes before any mechanistic claim.

## 7. Repository guide

- `01-topic/topic.md`: evolving hypotheses, including H1′ (residue × time-window state readout).
- `02-literature/literature.md`: bounded quick-map literature notes.
- `03-methods/methods.md`: v2 exploratory protocol with Tier 0/1/2.
- `05-analysis/discovery_log.md`: every attempted readout, including negatives and later corrections.
- `05-analysis/pilot_2027-01-01/`: pilot scripts/results.
- `05-analysis/scripts/` and `05-analysis/results/`: reusable extraction/tokenization/continuous-latent/window scripts and result tables for the new panel.
- `04-data/README.md`: provenance, download ledger and hashes. Raw MD/trajectory archives and large arrays are intentionally excluded from git.
