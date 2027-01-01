# Preliminary novelty scan for continuous ENSEMBITS latent-residual / SLAE convergence

Date: 2027-01-01. Bounded exploratory literature query performed while independent DHFR MD was running. Searches used the offered scholarly `paper_search` tools across arXiv/OpenAlex/Crossref/Europe PMC. Semantic Scholar returned rate-limited errors; this is not a systematic review and absence of a hit is not proof of priority.

## Relevant prior work found

1. **ENSEMBITS: an alphabet of protein conformational ensembles** — Shi & Oliver, arXiv:2605.13789, https://arxiv.org/abs/2605.13789. Introduces an ensemble-aware structure tokenizer, explicitly contrasting it with static-geometry PSTs that miss correlated motions/alternative states. The reported validation already establishes that the learned discrete/continuous ensemble representation carries information about local dynamics/flexibility. Therefore “a protein structure representation encodes local flexibility” or “tokens can reveal dynamics” is prior work, not our novelty.
2. **From Static Structures to Ensembles: Studying and Harnessing Protein Structure Tokenization** — Liu, Feng, Cao, Li, arXiv:2511.10056, https://arxiv.org/abs/2511.10056. Finds substantial semantic redundancy in discrete structure-token vocabularies (“structural synonyms”); multiple distinct tokens can represent nearly identical local geometry, and synonym swapping can generate conformational diversity recapitulating flexibility. This makes token redundancy/rarity and boundary effects a known concern. Our finding that RNase/2pu9 continuous residuals partly track token rarity/instability aligns with this general issue; the token-adjusted cross-model analysis is our attempt to quantify and limit it.
3. **SLAE: Strictly Local All-atom Environment for Protein Representation** — Chen et al., bioRxiv 2025, DOI 10.1101/2025.10.03.680398, https://doi.org/10.1101/2025.10.03.680398. Already introduces the all-atom local-environment representation/checkpoint used as our orthogonal readout. We did not invent SLAE or its angular-plasticity behavior.
4. Broader searches returned protein latent-diffusion/generative-ensemble and embedding interpretability papers, but no directly on-point paper in the returned top hits testing ENSEMBITS pre-quantization residual convergence with SLAE under the specific controls below.

## What remains a plausible specific contribution

The bounded search did not identify an earlier study reporting the following exact combination:

- use the **continuous pre-quantization ENSEMBITS latent**, not only a discrete token or static synonym perturbation;
- quantify residue-level cross-replica divergence in matched P100 time windows;
- residualize on local Cα RMSF, χ1 and RSA, and separately audit raw φψ variance, residue type/termini and nine same-encoder token-rarity/instability metrics;
- show cross-model convergence with **independently pretrained SLAE angular-plasticity residuals** in three non-homologous enzymes (corrected full-trajectory raw Spearman 0.274/0.390/0.374; token-adjusted partial 0.274/0.220/0.248), positive across all 51 windows;
- position it as a moderate measurement-level Tier 1 candidate signal rather than a discovered biological mechanism.

This is a plausible **methods/measurement-level incremental novelty**: a carefully controlled cross-representation observation about where local ensemble heterogeneity is encoded. It is not a new class of allostery, not causal evidence, and not a first demonstration that structure tokens/embeddings encode flexibility.

## Required language discipline

Defensible:

> We identify a reproducible, moderate cross-representation residual component of local ensemble heterogeneity in ENSEMBITS that is not exhausted by conventional flexibility descriptors or same-encoder token instability and converges with SLAE plasticity in three non-homologous enzymes.

Not defensible without further work:

- “first to show structural tokens encode protein flexibility”;
- “first continuous latent ensemble-dynamics method”;
- “novel allosteric mechanism/biomarker discovered”;
- “continuous latent is universally superior to discrete tokens” — discrete synonym redundancy can be useful (TokenMD), and our own discrete rDET is sparse/partly circular while continuous residual is only moderately correlated with SLAE;
- “independent of pretraining/homology” — exact target-ID absence in BioEmu-CATH/MISATO was audited, but homolog H-superfamily overlap and SLAE training remain unresolved.

## Next steps to substantiate novelty and impact

1. Conduct a systematic related-work search of structure-tokenizer interpretability, cross-model CKA/probing, and dynamical heterogeneity in protein representations; cite TokenMD and ENSEMBITS explicitly.
2. Replicate in genuinely held-out non-homologous proteins with frozen residuals and controls.
3. Demonstrate predictive utility for an external experimental/functional phenotype or perturbation beyond SLAE/baselines; that would move the claim from measurement novelty toward biological significance.
4. Audit SLAE training homology and test a checkpoint/retrained model outside target folds.

## Second-pass targeted queries (same date, while MD waiting)

Additional bounded queries covered (i) structure-tokenizer latent probing/interpretability, (ii) cross-model representation similarity and allosteric residues, (iii) latent embedding angular plasticity/cryptic pockets, and (iv) discrete-vs-continuous tokenization tradeoffs.

- **Protein Structure Tokenization: Benchmarking and New Recipe** — Yuan et al., ICML 2025, arXiv:2503.00089, https://arxiv.org/abs/2503.00089. Benchmarks discrete and continuous structure-tokenization choices; token representation tradeoffs are an active established topic, not a new question introduced by us.
- **Protein Structure Tokenization via Geometric Byte Pair Encoding** — Sun et al., ICLR 2026, arXiv:2511.11758, https://arxiv.org/abs/2511.11758. Explicitly notes that existing PSTs fix token size or rely on continuous vector codebooks; tokenization design/tradeoffs are recognized prior work.
- **Learning Structure, Energy, and Dynamics: A Survey of Artificial Intelligence for Protein Dynamics** — Tang et al., 2026, arXiv:2604.25244, https://arxiv.org/abs/2604.25244. Surveys AI prediction of protein dynamics; local flexibility/heterogeneity prediction is a crowded area, so our result should not be framed as first dynamics-from-AI demonstration.
- **Single-Sequence, Structure Free Allosteric Residue Prediction with Protein Language Models** — Kannan et al., 2024, bioRxiv, https://doi.org/10.1101/2024.10.03.616547. Uses PLM attention to propose allosteric residues; residue-level dynamic/allosteric prediction already exists, so downstream claims need head-to-head baselines and independent labels.
- **PASSerRank: Prediction of Allosteric Sites with Learning to Rank** — Tian et al., 2023, arXiv:2302.01717 (returned id arXiv:2302.01117 in query), https://arxiv.org/abs/2302.01117. Existing allosteric-site prediction benchmark; our score has not yet been compared with it.
- **Systematic Profiling of Encoder Architectures and Multimodal Embeddings in Protein Foundation Models Reveals Data Set-Driven Separability Regimes in Prediction of Allosteric and Orthosteric Binding Sites** — Bazarova & Verkhivker, JCIM 2026, https://doi.org/10.1021/acs.jcim.6c03114. Confirms protein foundation-model embeddings are already being probed for allosteric/orthosteric site signals; our contribution must be a specific controlled residual observation and/or demonstrate added predictive value beyond these baselines.

**Updated assessment from broader (still bounded) search:** no returned hit directly duplicated the exact ENSEMBITS-continuous-residual × SLAE-angular-residual cross-model test and its nine-token-metric control. However, every component neighborhood is active: tokenizer interpretability, token redundancy/flexibility, ensemble-aware tokenization, allosteric residue prediction from PLM embeddings, and foundation-model multimodal probing. Therefore novelty is **narrow methods/measurement-level**, not conceptual priority. A systematic review and head-to-head external utility test are required before any “first/novel state-of-the-art” manuscript wording.
