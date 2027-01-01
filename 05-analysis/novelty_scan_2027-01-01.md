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
- show cross-model convergence with **independently pretrained SLAE angular-plasticity residuals** in three non-homologous enzymes (full-trajectory raw Spearman 0.321/0.355/0.394; token-adjusted partial 0.339/0.213/0.234), positive across all 51 windows;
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
