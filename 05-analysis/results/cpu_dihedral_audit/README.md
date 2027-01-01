# CPU-only cross-protein raw-dihedral audit (three new enzymes)

Date: 2027-01-01. Original ATLAS full trajectories R1–R3, 10,001 frames each. For each residue we computed circular variance of raw backbone φ and ψ over all frames, averaged across replicas, summed φ+ψ variance, and correlated it across residues with the previously computed continuous ENSEMBITS latent `BW_z` and conventional residual z. No GPU/model calls; no new trajectories. This is descriptive overlap testing, not an independent functional validation.

| Protein | Spearman(raw φ+ψ circular variance, latent residual z) | Spearman(raw φ+ψ CV, `BW_z`) | Reading |
|---|---:|---:|---|
| E. coli DHFR `3dau_A` | +0.175 | +0.231 | weak positive only |
| Bovine RNase A `7rsa_A` | −0.091 | −0.187 | no positive overlap |
| FTR catalytic chain `2pu9_A` | −0.309 | −0.210 | negative |

The continuous latent residual is therefore not a simple positive restatement of local raw mainchain φ/ψ flexibility in these three enzymes. High-latent residues often have unremarkable raw dihedral variance: examples include DHFR Asp122 (latent residual z≈+1.83, raw φψ≈2.5th percentile), RNase A Ser32 (z≈+2.65, raw percentile≈22.1) and Ser15 (z≈+1.94, ≈12.3), and 2pu9 Thr3 (z≈+2.75, ≈2.8) and Cys80 (z≈+1.82, ≈15.7). DHFR's high-latent loop residues are mixed: Asp142 is raw-flexible (≈97.5th percentile), while several core/loop sites are not.

**What this supports:** the candidate continuous latent signal is non-redundant with several low-order descriptors (RMSF/χ1/RSA already regressed; raw φψ variance now audited) and is not merely measuring "more raw backbone torsion fluctuation". It is compatible with a higher-order local geometry/ensemble signature.

**What this does not support:** non-redundancy is not functionality or mechanism. The raw circular variance is a coarse one-residue summary and may miss correlated/relative motions; negative/weak correlations do not prove the latent signal is biological rather than model-specific. The 2pu9 cofactor-free cluster-collapse caveat remains, and DHFR's temporal prediction still awaits independent trajectories.
