# Runnable audits from review checklist: ENSEMBITS B/W decomposition and 24-protein panel constructs/homology

Date: 2027-01-01. CPU-only analysis of existing outputs/metadata while independent CUDA DHFR MD runs. These are technical audits, not new biological directions.

## 1. ENSEMBITS `BW_z` estimator: numerator B vs denominator W

For each 20 ns window across three new enzymes, existing matched-P outputs contain median within-replica paired-half distance `W_z` and between-replica half-latent distance `B_z`; `BW_z=B_z/W_z`. We merged window residual-z (after conventional covariates) and examined associations across residue×window observations.

| Protein | B median range | W median range | BW median range | Window trend BW–B ρ | Window trend BW–W ρ | residual-z vs B ρ | residual-z vs W ρ | raw BW vs B ρ | raw BW vs W ρ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| DHFR | 1.603–1.886 | 1.302–1.409 | 1.200–1.335 | +0.885 | −0.172 | +0.538 | +0.030 | +0.606 | +0.003 |
| RNase A | 1.945–4.292 | 1.335–1.565 | 1.243–2.990 | +0.971 | −0.645 | +0.780 | +0.167 | +0.886 | +0.104 |
| `2pu9_A` | 1.960–2.599 | 1.342–1.508 | 1.177–1.801 | +0.843 | −0.453 | +0.701 | +0.078 | +0.761 | +0.029 |

W varies only modestly (max/min≈1.08–1.17-fold), whereas B varies substantially, especially RNase (~2.2-fold). Across residues/windows, the continuous residual is much more related to higher between-replica divergence B than to low within-replica W. The denominator is not driving the candidate signal. W does drift downward in RNase/2pu9 over some windows and therefore contributes secondarily to the ratio; future reports should show B and W separately alongside BW.

This does not replace trajectory-level/independent force-field validation. It addresses the narrow estimator concern that high ratios might be generated mainly by unusually small W.

## 2. Frozen 24-protein metadata panel: canonical sequences, constructs and pairwise homology

Canonical FASTA sequences were retrieved from UniProt REST for 23/24 accessions; `5opz_A` has no UniProt accession in the frozen metadata, so canonical construct comparison is unavailable. Panel sequences were locally aligned to canonical entries; pairwise global BLOSUM62 identities were computed for all24 sequences. Files: `panel_construct_audit.csv`, `panel_pairwise_identity_pct.csv`, `panel_construct_homology_summary.json`.

### Construct/tag findings (must handle before held-out evaluation)

- **`1huf_A` (O68720):** panel length140 vs canonical468; local alignment identity≈97.76% over the retained segment. Extra **N-terminal GGGGG**, plus an unaligned terminal H. It is a truncated/engineered construct with low-complexity extension, not the full-length canonical sequence. Our previously downloaded/queued `1huf_A` should be masked/trimmed explicitly before residue mapping.
- **`1o1x_A` (Q9X0G9):** 12-aa unaligned N-terminal `MGSDKIHHHHHH` (includes His-tag) relative to canonical143-aa sequence; panel155. Mask tag before mapping.
- **`2j6a_A` (P53738):** 6-aa C-terminal `HHHHHH` tag; panel141 vs canonical135.
- **`1v30_A` (O58558):** C-terminal `LEHHHHHH`; panel124 vs canonical116.
- **`2w9y_A` (Q9TZ51):** N-terminal `GA`; panel140 vs canonical138.
- **`2xrh_A` (O25423):** 7 unaligned N-terminal residues `AIDPFTM`; panel100 vs canonical152, flagged as construct/truncation requiring mapping.
- **`1rss_A` (P17291):** one unaligned N-terminal M relative to canonical; minor start/annotation discrepancy.
- Several entries are naturally much shorter than canonical because they are domains or mature chains rather than cloning tags: e.g. `7rsa_A` 124 vs150 is mature RNase A after signal peptide; `2pu9_A`110 vs118 lacks the8-aa N-terminal extension (we already used the exact offset); `1btk_A`169 vs659 and `1o4k_A`108 vs536 are domain constructs; `2j6a_A` etc combine tags. `2jdd_A` has same length146 but only≈85.6% local identity to its annotated canonical entry, which warrants isoform/mapped-sequence verification before use. `5opz_A` cannot be canonical-audited from metadata.

Our three main discovery proteins are clean for this audit: `3dau_A` exactly matches canonical P0ABQ4 length159; `7rsa_A` is 100% identical over mature124-aa RNase A (canonical includes signal peptide); `2pu9_A` is100% identical over its110-aa segment with the known8-aa offset.

### Pairwise homology findings

The24 proteins are not24 independent evolutionary families. Pairs with global identity≥20% include:

- `2w9y_A`–`1rss_A` **39.0%**
- `1o4k_A`–`1rlk_A` **33.1%**
- `1gqv_A`–`2end_A` **31.1%**
- `3dau_A`–`2jdd_A` 28.1%
- `1gqv_A`–`2xrh_A` 27.2%; `1v30_A`–`1rss_A` 26.8%; `2pu9_A`–`2xrh_A`25.2%; `1btk_A`–`2y44_A`24.7%; `7rsa_A`–`1o1x_A`23.3%; lower pairs below.

For held-out generalization, group proteins by sequence/CATH/ECOD family before splitting; do not count all21 as independent. At minimum the ≥30% pairs and same-family ribonucleases/kinases should stay within the same training or test partition. Tags/artifacts must be masked before residue-level comparison.

## Audits not yet run here

- Random-vs-contiguous temporal split / block-bootstrap estimator sensitivity and ensemble-size/sampling-interval curves require re-encoding variants; not run in this CPU-only pass.
- NMR S²/HDX database coverage against the panel was not yet checked; coverage must be verified before treating those as external endpoints.
