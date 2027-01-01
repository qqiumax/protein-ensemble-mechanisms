# Prediction-benchmark scoping: how to turn the Tier-1 hint into a model-free predictor

Date: 2027-01-02 (goal round 23). Purpose: respond to user clarification — use stable signals to solve prediction problems, but do not stay inseparable from ENSEMBITS/SLAE. This is a scoping/protocol document, **not new results**. No model-centric analysis was run; no large download was started. Sources below are public metadata inspected via web search/tools or already-local files; availability must be rechecked before use.

## 1. Decision rule for independence

1. Final predictor inputs must be computable from raw coordinates/sequences/physics **without ENSEMBITS or SLAE**.
2. Prediction target/label must **not** be a residual, embedding, token or score of either model. Targeting E/A/C/D or token metrics is distillation/explainability, not independent prediction.
3. ENSEMBITS/SLAE may serve only as hypothesis generators or optional benchmark comparators. Report a teacher-free baseline and a teacher-free final model.
4. Unit of generalization is protein/domain/fold (or independent experimental entry), never random residue split within the same trajectory. Freeze features/model before held-out evaluation.
5. A model-derived quantity C/D/E/A itself is not a biological predictor. Only a raw observable distilled from the hypothesis (e.g. backbone-neighborhood geometry dispersion, BNGD) can be tested for independence.

## 2. Candidate model-free features (from existing insights)

### F1 — backbone-neighborhood geometry dispersion (BNGD), primary candidate
Computed solely from raw backbone N/CA/C coordinates using generic geometry (not ENSEMBITS outputs):
- each residue/frame: orthonormal local N/CA/C frame; relative frame rotation/translation to K=16 Cα-nearest neighbors; own and neighbor φ/ψ; neighbor identity turnover;
- per residue across frames/replicas: total dispersion, within-replica dispersion, between-replica dispersion, between/within ratio; components relative-frame rotation, translation (Å), dihedral, neighbor turnover.
- Rationale: this is the model-free counterpart of the explicit ENSEMBITS input-space geometry that explained substantial shared variance (round16/N11). It exists without any neural model. Candidate interpretation: persistent local backbone-neighborhood geometry / replica-specific local substate may predict independent dynamics or thermal behavior.

### F2 — side-chain local chemical geometry (secondary)
- external heavy-atom radial environment dispersion (element-type resolved; round17) and internal side-chain local-coordinate/pair-distance dispersion (round18), computed from raw all-atom coordinates.
- Current natural association with SLAE A weak and mostly conventional mobility; keep as secondary features, not primary bet.

### Baselines that must be included
RMSF (Cα/side-chain), RSA, DSSP/secondary structure, χ1–χ3 amplitudes, packing/contact counts, neighbor count/density, residue type, and simple sequence/structural exposure. If BNGD does not add held-out prediction beyond these, the Tier-1 hint has no demonstrated independent predictive utility.

### Forbidden at final-prediction time
ENSEMBITS/SLAE embeddings, residuals E/A/C/D, raw BW_z, token metrics, or any target-derived quantity. These may appear only in retrospective association plots.

## 3. Candidate prediction targets/label sources

| Source | Public facts found | Independent label type | Pros | Limits / feasibility |
|---|---|---|---|---|
| **mdCATH** | 5,398 CATH domains; 5 replicates each at five temperatures 320–450 K (320/348/379/413/450); coordinates/forces every 1 ns; 134,950 trajectories, total ~3.3 TB, hosted Hugging Face `compsciencelab/mdCATH` ([dataset card](https://huggingface.co/datasets/compsciencelab/mdCATH), [Sci Data 2024](https://doi.org/10.1038/s41597-024-04140-z)) | Simulation-derived raw dynamics: residue RMSF/RMSD/local unfolding/flexibility at elevated temperature; can be recomputed from raw coordinates | Huge domain coverage; multiple temperatures/replicas enables domain/fold-held-out prediction; completely unrelated to ENSEMBITS/SLAE | Simulated, not experimental; high temperatures are thermal-stress conditions; full download huge. Direct `huggingface.co` timed out from this machine earlier, but `hf-mirror.com` worked in earlier project scoping. Need subset/manifest, not full archive. |
| **Experimental NMR S² dataset** | Zenodo V2 record `14192555` (parent doi `10.5281/zenodo.10977725`; V1 record `10977725`) supplementary data for “Gradations in protein dynamics captured by experimental NMR…” includes an experimentally measured NMR order-parameter S² dataset; V2 is a single zip ~3.17 GB, V1 single zip ~41 MB; preprint text snippet references ~42 S2 entries/structures | Experimental residue-level ps–ns dynamics/order parameters | Gold external experimental target; independent of both models | Sparse relative to mdCATH; V2/V1 file contents/coverage not yet inspected locally; direct network/time may be limiting. Need verify per-protein coverage, construct/numbering mapping, and whether S² files are in V1 or V2 before download. |
| **Start2Fold HDX** | 57 entries; exact UniProt overlap with current panel only discovery DHFR P0ABQ4 (STF0011) and RNase A P61823 (STF0046); 0/21 held-out panel overlap (round6 partial scouting) | Folding/stability hydrogen-exchange protection classes | Experimental; accessible small XML entries | Too small/overlapping; labels mostly folding/stability protection, not equilibrium local dynamics; crosstalk with discovery proteins. Low priority. |
| **ProteinGym DMS** | ProteinGym v1.0 over 250 standardized DMS assays; ProteinGymPy snippet mentions 217 DMS substitution assays ([Zenodo](https://zenodo.org/records/15293562)) | Sequence-level fitness/mutation effect | Large, external, functionally meaningful | Not directly a conformational-heterogeneity measurement; requires structural/MD feature generation for many assays and mapping; near-term alignment poor. Possible later functional validation for a static feature proxy. |
| **ProteinGym / PDB B-factors** | Experimental B-factors widely available | Weak flexibility proxy | Easy coverage | Crystal packing/refinement confounds, not true solution dynamics; auxiliary only, not primary gold label. |

## 4. Existing local asset enables no-download feasibility pilot

Already present locally from earlier DHFR-homolog screening (gitignored data): `04-data/external/mdCATH/mdcath_dataset_1juvA00.h5` (~909 MB, SHA-256 and provenance in `05-analysis/dhfr_validation/README.md`; domain `1juvA00`, T4 DHFR-like homolog, 193 residues, 3,074 atoms, not E. coli DHFR). HDF5 inspection this round confirms groups for temperatures `320,348,379,413,450`, five replicas each, and arrays `coords`, `rmsf`, `rmsd`, `dssp`, `gyrationRadius`, `forces`. Coordinate frame counts observed: 430 at320 K, 440 at348 K, 450 at379 K, 450 at413 K, 440 at450 K per first replica.

**What can be done immediately (pipeline feasibility, not generalizable prediction):**
- Extract raw protein backbone N/CA/C from `coords` using elements/resnames/resids topology; compute BNGD at near-physiological 320 K across five replicas without any ENS/SLAE.
- Define a model-free target from the same external dataset, e.g. residue-level thermal flexibility/stress response at 348 K or higher (RMSF from raw coordinates or provided `rmsf`, local backbone displacement/order loss), held out from feature computation. Because only one domain is local, evaluation is within-protein (e.g. held-out replica/residue-block CV); it can only establish code correctness/signal plausibility, not across-protein generalization.
- Check whether BNGD adds to conventional raw baselines in this single-domain sandbox. If no signal even here, reconsider target/features before downloading more.
- Must not touch the primary DHFR frozen-time-envelope validation; mdCATH has no exact E. coli `3dauA` domain and remains a separate question.

**To obtain real generalization evidence:** after choosing the target and getting approval for network use, fetch a prespecified subset of mdCATH domains via the working mirror (e.g. tens of domains balanced across CATH architectures, excluding domains overlapping discovery proteins), split by CATH architecture/fold. Do not download the full3.3 TB. Then freeze features and evaluate held-out domains. For experimental gold validation, inspect experimental S² archive availability and map to compatible proteins.

## 5. Recommended prediction question (candidate, to freeze before running)

**Primary model-free prediction question:** *Does residue-level persistent local backbone-neighborhood geometry dispersion (BNGD) at a near-physiological condition predict which local regions gain flexibility / lose backbone structure under mild thermal stress (or in an independent replica/condition), beyond conventional RMSF/RSA/secondary-structure/exposure baselines?*

Why this is a fair independent test:
- Features BNGD are raw geometry; target is raw MD behavior at a different condition or independent replicate; neither uses ENSEMBITS/SLAE.
- It directly tests the hypothesis distilled from Tier 1: persistent backbone-neighborhood geometry may be a meaningful model-free order parameter.
- Negative result is decisive: if BNGD has no incremental prediction over conventional baselines on held-out domains, Tier 1 remains a representation-diagnostic finding, not a deployable predictor.

**Secondary experimental validation:** If mdCATH signal appears, test a static/short-trajectory proxy on experimental NMR S² or other independently accessible dynamic labels; only experimental agreement supports biological predictive utility.

## 6. Immediate next actions and gates

1. **No more ENSEMBITS/SLAE introspection under this track.** Existing representation results are frozen as hypothesis source/diagnostic pilot.
2. Run a bounded local mdCATH single-domain data/feature feasibility check (read-only existing h5, raw backbone only; no models; no download).
3. If feasibility works, draft a prespecified multi-domain protocol (target, splits, baselines, metrics, preprocessing) before fetching more data; network/hard-drive approval required for any multi-GB subset.
4. Success criteria: held-out domain/fold incremental accuracy/R² above conventional baselines plus calibration/uncertainty; ablation with ENS/SLAE removed is the main model. Failure criteria: no incremental signal or only single-domain/within-protein artifact → stop and report negative result.

## 7. Sources/links recorded in this scoping

- mdCATH dataset card: https://huggingface.co/datasets/compsciencelab/mdCATH ; paper https://doi.org/10.1038/s41597-024-04140-z (facts from web-search snippets; direct huggingface.co fetch timed out locally this round; local mirror worked previously).
- Experimental NMR S² supplementary data: https://zenodo.org/records/14192555 (V2, 3.17 GB single zip inspected earlier via Zenodo API); V1 https://zenodo.org/records/10977725 (41 MB single zip); preprint https://doi.org/10.1101/2024.07.17.603933.
- ProteinGym v1.0: https://zenodo.org/records/15293562 ; ProteinGymPy assay count from PyPI search snippet.
- Start2Fold: https://bio2byte.be/start2fold/ (57-entry protein table parsed earlier; exact overlaps DHFR STF0011, RNase A STF0046).
- Local mdCATH file/provenance: `05-analysis/dhfr_validation/README.md`, `04-data/external/mdCATH/mdcath_dataset_1juvA00.h5` (gitignored binary).
