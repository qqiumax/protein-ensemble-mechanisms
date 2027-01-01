# Downstream uses of the Tier 1 continuous-latent residual candidate

Date: 2027-01-01. Think-piece and prioritized experimental/analysis plan while independent DHFR MD runs. The Tier 1 signal is a **measurement-level candidate**, not a validated functional predictor. All downstream uses below require frozen, out-of-sample evaluation against matched baselines; current three proteins are discovery data and cannot serve as confirmation.

## What the signal is and is not

The candidate is the residue×window (or full-trajectory) ENSEMBITS continuous-latent replica-divergence residual after adjusting for local Cα RMSF, χ1 and RSA. It converges with independently pretrained SLAE angular-plasticity residual in DHFR, `2pu9_A` and RNase A (raw full-trajectory Spearman +0.321/+0.355/+0.394; after controlling nine token-rarity/instability metrics partial +0.339/+0.213/+0.234). It is moderate, correlational and partly shared with same-encoder quantization boundaries. It should not yet be marketed as an allosteric-site, cryptic-pocket, disease or mutation predictor.

## Practical score definitions to try

1. **Cross-model consensus heterogeneity:** within a protein, `H_i = (z(ENSEMBITS residual_i) + z(SLAE angular residual_i))/2`, using full-P100 per-residue values. Advantage: downweights sites seen by only one representation; directly exploitable now from saved CSVs.
2. **Token-adjusted ENSEMBITS residual:** regress continuous residual rank on the nine token metrics and use the residual as a more conservative score. It is still partly derived from the same encoder, so not an independent biological quantity.
3. **Trajectory×residue dynamic score:** use the same consensus within each 20 ns window for temporal prioritization. Current window results come from only three replicas; single-trajectory scores would need a different sampling design.
4. **Raw component scores separately:** ENSEMBITS residual and SLAE residual should be reported side by side to see whether any downstream association is driven by only one representation.

## Prioritized downstream uses

| Priority | Use case | Required independent endpoint | Matched baseline / controls | Feasibility / caveat |
|---|---|---|---|---|
| 1 | **Simulation QC: detect cofactor-free or misfolded-state relaxation hot spots** | Holo vs apo/oxidized vs reduced trajectories of same protein; raw cofactor/thiol geometry | RMSF, RSA, raw dihedral variance, random residues | `2pu9_A` already shows a concrete warning: free CYS, no Fe–S, R3 Cys78 cluster collapses. Consensus residual may be useful as an artifact/plasticity alarm, not a native allosteric predictor. Non-glamorous but defensible near-term use. |
| 2 | **Triage residues for dynamics/perturbation follow-up** | Experimental NMR relaxation/HDX-MS or hydrogen exchange and functional measurements on predicted sites vs matched controls | Equal RSA/RMSF, residue type, sequence neighborhood, terminal/static-structure predictors | Direct extension of Tier 1. Current examples: DHFR loop sites, RNase polar loop sites, 2pu9 cofactor-region cluster. Needs prospective selection; no new predictor claim yet. |
| 3 | **Allosteric/regulatory-site prioritization** | External curated allosteric-site labels not used in discovery (e.g. allosteric-site benchmarks/databases) on held-out proteins | Local flexibility/χ1/RSA baselines; single-model scores; published allosteric predictors (PASSerRank etc.); residue-type/terminal controls | Biologically attractive: DHFR high-residual regions are known dynamic/allosteric loops while classical catalytic Asp27/Phe31 are not high. However PLM allosteric-residue prediction is crowded and our score has never been compared on an external benchmark. Must predefine label mapping, specificity/sensitivity, AUROC/precision-recall and multiple-testing correction. |
| 4 | **Cryptic-pocket / transient-cavity detection** | Held-out proteins with experimentally/independently defined cryptic pockets; pocket-lining residue labels | Static pocket detectors, RMSF/RSA/raw fluctuations, SLAE-only/ENSEMBITS-only | High-value drug-discovery use because ensemble heterogeneity could mark transient cavities. Requires docking/cavity analysis or a benchmark such as CryptoBench; correlational residue hotspots are not pockets. Current 2pu9 artifact warning applies. |
| 5 | **Variant-effect / mutation sensitivity** | Deep mutational scanning or clinical variant functional labels on proteins with usable independent ensembles | Standard evolutionary conservation, pLMs, structural stability predictors, local flexibility | Attractive longer-term impact if high consensus marks regulatory/allosteric mutation sites or intolerance. But direction is unknown: high plasticity might mean tolerance, gain-of-function hotspots, or instability. Requires mapping and careful leakage control; current three proteins are too small for this. |
| 6 | **Evaluate generative conformational ensembles** | Independent MD or experimental ensembles versus BioEmu-type generated ensembles on held-out proteins | Raw RMSF/dihedral/pocket metrics, token-only baselines | Ask whether generated ensembles reproduce the same cross-model consensus hotspots as reference dynamics. Could turn the score into an ensemble-quality diagnostic, but generative AI-for-dynamics is a crowded field and same-trajectory model correlations limit independence. |
| 7 | **Rare-token/model-artifact auditing** | No external labels needed; compare continuous residual with token metrics and random checkpoints/ablations | All nine token metrics; shuffled or undertrained encoders | Already partly done in three proteins. Mainly a methodological safeguard, not a standalone biological discovery. |

## Recommended first concrete experiments

### Now / CPU-only existing data

1. Build the two-component consensus table from saved ENSEMBITS and SLAE residual z scores for the three discovery proteins, with separate ENSEMBITS-only, SLAE-only, raw and token-adjusted versions. Treat as hypothesis-generating only.
2. Freeze score formulas and reporting conventions before touching a new protein.
3. Select one external endpoint and one held-out protein set. Highest-value tractable first target is **literature/curated allosteric or regulatory residues** with strict matched controls; this is closer to the current data than cryptic pockets or DMS and directly tests whether the consensus is more than a generic flexibility score.
4. Define specificity controls in advance: matched RSA/RMSF/residue type, terminus exclusion, proximity to catalytic sites, cross-representation agreement, token-adjusted score. Report both residue-level enrichment and protein-level consistency.

### Once GPU is free / existing panel expands

5. Run the frozen pipeline on held-out proteins from the selected panel, including the already downloaded `1huf_A` once processed, and report all proteins not selected positives. Do not tune on results.
6. Compare consensus score with established allosteric predictors and simple biophysical baselines. A useful score must add information beyond RMSF/RSA/SLAE-only/ENSEMBITS-only.

### Longer-term high-impact path

7. Prospective prediction on held-out proteins or mutants followed by experimental test: pick top consensus residues (excluding known catalytic/artifact candidates), mutate vs matched controls, and measure dynamics/function. DHFR loop-interface sites are the natural first test because a concrete contact/φψ temporal correspondence already exists; `2pu9_A` requires holo/redox conditions first.
8. Cryptic pockets or variant effects only after the score shows external enrichment; they require substantial new data/labels and are not immediate paper-ready claims.

## Strategic positioning

- **Near-term realistic:** a conservative cross-model heterogeneity score for simulation QC/triage and for generating testable residue-level dynamic hypotheses.
- **Medium-term ambitious:** a lightweight ensemble-dynamics annotation tool that adds predictive value beyond flexibility for allosteric/regulatory regions.
- **Not yet supportable:** allosteric site detector, cryptic-pocket detector, drug response or clinical mutation predictor, disease biomarker, or therapeutic target discovery.

The fastest path to a biologically meaningful downstream result is to stop analyzing the same three proteins and test one frozen consensus score against an external label set with matched baselines. The fastest honest negative outcome is also valuable: if token-adjusted consensus loses to RMSF/RSA or misses known allosteric labels, the signal remains an interesting representation-level measurement rather than a functional predictor.

## Initial consensus tables generated (hypothesis-generating only)

`05-analysis/results/slae_panel/tier1_consensus_scores_three_discovery_enzymes.csv` contains, for every residue in the three discovery enzymes: ENSEMBITS residual-z, SLAE angular residual-z, raw mean consensus, token-adjusted ENSEMBITS residual-z and token-adjusted consensus. These are in-sample discovery scores, not validation.

- **CORRECTED χ1 VERSION:** DHFR raw consensus top is now Gly121, Ala143, Asp122, Glu120, Thr123, His149, Tyr111, Asp142 — dominated by FG-core/C-terminal regions; the pre-correction Met20-end-dominated top list is superseded. RNase top: Asp14, Gln101, Asn24, Gln28, Val118, Ser15, Ser16, His48. `2pu9_A` top: Lys2, Glu77, Thr3, Cys78, His79, Ala6, Cys80, Leu4. Use `tier1_consensus_scores_three_discovery_enzymes_corrected.csv`; token-adjusted consensus ranking has not yet been rebuilt.
- RNase A raw top: Gln101, Ser15, Gln28, Asp14, Ser16, Asn24, Val118, Ser18; token-adjusted top: Gln28, Asp14, Ser15, Lys61, Asn24, Gln101, Ser80, Ser18. These are candidate polar loop/active-site-region residues for perturbation triage, not validated allosteric sites.
- `2pu9_A` raw top: Glu77, Lys2, Thr3, Cys80, Cys78, Ser108, Ala6, Asn9; token-adjusted top: Lys2, Cys80, Cys78, Glu77, Thr3, Asn9, Ala94, Ser108. The active-site-region cluster survives token adjustment, but the CPU raw-geometry audit still warns it may be cofactor-free cluster relaxation. Do not prioritize it as a native redox mechanism without holo/experimental validation.

The immediately testable downstream hypothesis is therefore residue prioritization for perturbation/dynamics experiments (DHFR loop sites first, RNase polar loop sites second, `2pu9_A` only after holo-state control), plus external allosteric-label benchmarking. The consensus score has not yet been shown superior to RMSF/RSA or existing predictors.
