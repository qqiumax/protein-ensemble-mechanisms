# Self-audit: homology / pretraining overlap and circular reasoning

Date: 2027-01-01. Scope: the current Tier-0 report and analyses up to RNase A + DHFR joint SLAE analysis.

## 1. Homology among analyzed proteins

Pairwise global alignment was performed on the six analyzed ATLAS sequences with Biopython `PairwiseAligner` (global, BLOSUM62, open gap −11, extend gap −1). Identity = identical aligned columns / total alignment length including gaps.

| Pair | Identity | Pair | Identity |
|---|---:|---|---:|
| 2qev_A–3mx7_A | 0.7% | 3mx7_A–4xo1_A | 2.2% |
| 2qev_A–1utg_A | 0.0% | 3mx7_A–3dau_A | 10.9% |
| 2qev_A–4xo1_A | 0.7% | 3mx7_A–7rsa_A | 11.5% |
| 2qev_A–3dau_A | 0.6% | 1utg_A–3dau_A | 1.2% |
| 2qev_A–7rsa_A | 2.4% | 4xo1_A–3dau_A | 0.6% |
| 3mx7_A–1utg_A | 0.0% | 1utg_A–4xo1_A | 0.0% |
| 3mx7_A–3dau_A | 10.9% | 1utg_A–7rsa_A | 0.0% |
| 3mx7_A–7rsa_A | 11.5% | 4xo1_A–7rsa_A | 0.0% |
| 3dau_A–7rsa_A | 0.0% |  |  |

- Range 0–11.5%; no pair is a close sequence homolog.
- ECOD family annotations are distinct: PBP_GOBP (`2qev_A`), FAIM1 (`3mx7_A`), Uteroglobin (`1utg_A`), GnsAB_toxin (`4xo1_A`), DHFR_1 (`3dau_A`), RnaseA (`7rsa_A`).
- Therefore the DHFR–RNase A cross-enzyme replication is not a same-family homolog replication. It is also not a random proteome sample: both are classical, well-characterized PDB folds, so generalization to unseen folds remains untested.

## 2. Pretraining/checkpoint overlap: unresolved

- **SLAE:** trained on a sequence-augmented CATH set (337,936 ESMFold/ProteinMPNN structures; paper Methods “Pretraining Structure”); latent space evaluated on mdCATH. Our ATLAS chains are PDB/CATH-like domains and could share exact domains or homologs with that CATH set. Exact ID/H-score-family overlap has not been audited because the training manifest is not in the local release.
- **ENSEMBITS:** trained on BioEmu-CATH (1,072 training-domain ensembles after exclusion) + MISATO (PDBbind-derived MD; ~14k training complexes in the 80% split), per paper Appendix B.2. ATLAS proteins are PDB entries; exact membership of `3dau_A`, `7rsa_A`, the pilot or inherited proteins in either corpus is not known locally.
- A text search over the local inference-only ENSEMBITS/SLAE release code/configs found no analyzed-chain IDs, but the training manifests/data are not shipped, so this is **not** evidence of no overlap.
- Neither method was fine-tuned or trained by us; no labels from our proteins were used. The risk is not supervised label leakage, but familiarity with similar local structures/folds and possible overlap of MD-derived geometry in ENSEMBITS.
- **Required audit before a generalization/novelty claim:** map each ATLAS UniProt/PDB ID to CATH domains and compare against BioEmu-CATH/MISATO training IDs and CATH H superfamilies used by SLAE; compute sequence identity to training domains; repeat key results on proteins with no exact/homolog overlap or on a checkpoint retrained without them.

## 3. Circular-reasoning audit

| Claim / analysis | Circular or potentially circular? | Assessment |
|---|---|---|
| Strict rDET → higher continuous `BW_z` | **Yes, partly.** rDET is a discrete quantization of the same encoder latent `z` used for `BW_z`. | Valid as evidence that continuous latent divergence is the smoother underlying readout and that binary token flips are not random half-split noise. **Not independent validation of ENSEMBITS or of a mechanism.** |
| rDET residual higher after conventional covariates | **Same-encoder circularity remains.** Covariate regression removes conventional flexibility from `BW_z`, but rDET was defined from that encoder. | Shows the conventional-flexibility component does not exhaust the token-associated variation. It does not prove a new biological mechanism. |
| rDET association replicated in RNase A/DHFR? | Cross-protein replication is real (different proteins), but both use the same encoder and rDET→BWz link is same-model. | RNase A strongly replicates the internal structure; DHFR dissociates discrete hits from continuous ranks. Supports component reliability, not external validity alone. |
| SLAE residual ↔ ENSEMBITS residual | **Less circular, not independent.** SLAE and ENSEMBITS are separately pretrained, with different inputs (all-atom chemistry vs backbone ensemble geometry). But both read the same 100 trajectory frames, and residualization cannot perfectly separate shared physical flexibility. | ρ≈0.32 full trajectory and up to ≈0.37 in some windows is genuine cross-representation convergence, not a same-latent identity. Still correlational and both may encode the same physical motions; it is not experimental confirmation. Shared PDB pretraining bias is unaudited. |
| DHFR loop-region waves and raw contact/φψ correspondence | **Post-hoc selection risk.** Regions (Met20-end22–26, FG119–123, Cterm142–150) were named after inspecting residual peaks in the same DHFR trajectories. Contact and torsion tests were then computed in the same windows/trajectories. | Strong internal structural coherence and not explainable by RMSF timing, but not an independently confirmed discovery. Need preregistered regions/phases and replication in independent trajectories/force fields. |
| DHFR window seed/window-length robustness | Not independent biological replication. | Random split seeds only resample frames; overlapping windows are correlated. They test numerical stability, not reproducibility of biological timing. |
| RNase A persistent hotspots + global drift | Hotspots were discovered in the same 100 ns data and then traced across windows. | Persistent rankings are internal stability. Global rise tracks raw RMSD/φψ (ρ≈0.97/0.80) and is largely conventional drift. Residual hotspot association with rDET is cross-protein replication but still same encoder. |
| Covariate residual “new signal” | **Partly rhetorical/tautological.** Residuals are orthogonal to included covariates by construction. | “Not explained by these covariates” is established; “new physical quantity” is not. Omitted conventional variables, nonlinear coupling and force-field artifacts remain. Absence of explanation by four raw geometry tests is not proof of a new mechanism. |
| Functional interpretation at active-site/loop residues | **Post-hoc narrative risk.** No formal enrichment test powered; residues inspected after signals found. | Treat as hypothesis-generating only. Need independent functional annotation, matched controls, held-out proteins, and ideally perturbation/experiment. |

## 4. Multiple exploration and statistical risk

- Many variants were tried: token L0/L1/L2, thresholds, early vs full windows, four raw geometry readouts, continuous latent, multiple residual models, DHFR/P90, sliding window lengths/seeds, SLAE metrics. `discovery_log.md` records them, but reported p-values are unadjusted, descriptive and selected from this search.
- RNase A's rDET–residual p≈8.7×10⁻⁵ is the strongest single result and was on a prespecified new panel protein; however the rDET→BWz relation is same-encoder and the readout/model family was developed on earlier data. It is not a preregistered confirmatory test.
- Residues within a protein and overlapping windows are not independent replicates. Only proteins/trajectories are independent biological/simulation units; with two new enzymes and three trajectories each, external n is small.

## 5. Current defensible claim

> ENSEMBITS's continuous pre-quantization latent contains reproducible residue-level replica divergence beyond several conventional low-order flexibility/chemistry descriptors; the same variation is reflected by discrete token instability and partially by independent SLAE residual plasticity. In DHFR, its time-window residual co-varies with loop-region contact/torsion changes. This is a promising Tier-0/measurement-level signal candidate.

Not yet defensible:

- that a new physical mechanism or new class of allosteric site has been discovered;
- that the signal is independent of pretraining overlap/fold familiarity;
- that DHFR's temporal ordering is a general biological law;
- that RNase A's global drift is functional rather than relaxation/sampling;
- that any reported exploratory p-value is confirmatory.

## 6. Priority actions to reduce these risks

1. Audit exact PDB/UniProt/CATH IDs of analyzed ATLAS chains against BioEmu-CATH, MISATO, and SLAE CATH training manifests; report exact overlap and homolog-level overlap.
2. Freeze DHFR region/phase predictions now and test on independent trajectories/force field/MD dataset without re-tuning windows.
3. Predefine an external functional endpoint and matched controls; evaluate continuous residual out-of-sample across proteins.
4. Complete third independent protein (`2pu9_A`, archive downloaded and verified) and additional non-homologous proteins; report all proteins, not selected hits.
5. For any final mechanism claim, require perturbation or experimental validation independent of both pretrained representations.
